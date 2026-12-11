export <- F
# A. initial -----------------------------------------------------------------
set.seed(1)
# bkp <- readRDS("tmp/backup_kse_2026-12-04.RDS")
######## Гайдлайн: 
# - Многоуровневые списки для циклов вложенности 2-3-4 не создавать, 
#     вместо этого делать одноуровневые списки для возможности прохода одним циклом, 
#     в перспективе - распараллеливания 
# - Стандартизация: распареллеивание всегда 1 пакетом, прогресс-бары 1 пакетом (pbapply?), и т.д. 
# - Избегать создания функций, используемых однократно: вписывать все это внутрь алгоритма 
# - Исходные данные записывать в переменные df_...: 
#     df_raw (исходные) -> 
#     df_sparsed (Убираем переменные с более чем 10% NA) -> 
#     df_imputed (после восстановления пропусков) -> 
#     df_uncor (после исключения скореллированных параметров)
# - Исходные списки параметров записывать в par_...: 
#     par_full (полный список) -> 
#     par_corr (=par_remove?) (список скоррелированных на удаление) -> 
#     par_uncor (оставшиеся нескоррелированные) 
# - Все прочие объекты, нужные для экспорта, записывать в res$... (таблицы) и pic$... (графики)
# - Остальные объекты, нужные для многократного использования (но не экспорта), записывать в tmp$... 
# - Остальные объкеты, нужные лишь 1-2 раза, не создавать или удалять сразу после использования
# - Временные переменные, создаваемые внутри циклов, удалять всегда

# library(future.apply)
suppressPackageStartupMessages({
    library(mice)
    library(mclust)
    library(cluster)
    library(parallel)
    library(progress)
    library(tidyverse)
})

custom_save <- function(pp, nm){ 
    if(export){ # Хорошо бы сохранять в pdf/svg для векторного качества
        ggsave(paste0("export/", nm, "_", Sys.Date(), ".png"), 
               pp, width = 8, height = 5, dpi = 300)
    } else {pp} # Хорошо бы сохранять в pdf/svg для векторного качества
}

res <- list()
pic <- list()
tmp <- list()
time0 <- time1 <- Sys.time()
functions_classification <- readxl::read_excel("FunctionsList.xlsx", sheet = 1)

load(paste0("export/", sort(dir("export", pattern = glob2rx("*data_extracted*RData")), decreasing = TRUE)[1]))
biome <- as.character(random_points$USGS.Ecological...GLC_Des)
df_raw <- random_points %>% 
    sf::st_drop_geometry() %>% 
# Отбираем ТОЛЬКО  числовые показатели 
# Категории  НЕ превращаем в числа, а временно исключаем
    select(where(is.numeric)) %>%
    select(-any_of(c("id", "ID", "lon", "lat", "Участок", "Plot", "wc"))) %>% 
    `colnames<-`(make.names(colnames(.), unique = TRUE)) %>% 
    mutate_all(~as.numeric(scale(.x))) %>% 
    as_tibble()
# Убираем переменные с более чем 10% NA
tmp$na_ratio <- apply(df_raw, 2, function(x) mean(is.na(x)))
df_sparsed <- df_raw[,tmp$na_ratio <= 0.12]
cat("\nКоличество почвенных параметров для расчета до импутации:", ncol(df_sparsed), "\n")
Sys.time() - time1

# B. Обработка пропущенных данных --------------------------------------------
time1 <- Sys.time()
cat('\nОбработка пропущенных данных, ~7 минут\n')
imputed <- futuremice(
        # df_sparsed[1:1000,1:2], 
        df_sparsed,
        m = 10, 
        maxit = 5, # set 10 for final run
        method = 'pmm', 
        n.core = 10, # 500 MB per thread
        parallelseed = 10
)

df_imputed <- 1:10 %>% 
    map_dfr(
        ~.x %>% 
            complete(imputed, .) %>% 
            mutate(id = 1:14063) %>% 
            as_tibble,
        rbind    
        ) %>% 
    pivot_longer(names_to = "nm", values_to = "vl", -id) %>% 
    pivot_wider(names_from = nm, values_from = vl, values_fn = mean) %>% 
    select(-id)

tmp$miss <- sapply(df_imputed, function(x){sum(is.na(x))})
tmp$miss <- sort(tmp$miss[tmp$miss > 0], decreasing = TRUE)
cat(
    "По-прежнему с пропусками остаются переменные: \n",
    paste0(paste0(tmp$miss, " пропусков: ", names(tmp$miss)), collapse = "\n")
)

df_imputed <- df_imputed[,sapply(df_imputed, function(x){sum(is.na(x))}) == 0]

# Проверка на бесконечные значения
if(any(sapply(df_imputed, function(x) any(is.infinite(x))))){
    cli::cli_abort(paste0(
        "⚠ Обнаружены бесконечные значения в переменных: ", 
        paste0(colnames(df_imputed[,sapply(df_imputed, function(x) any(is.infinite(x)))]), collapse = ", ")
    ))
} else {
    cli::cli_alert_success("Бесконечные значения не обнаружены ✓\n")
}
cat("\nКоличество почвенных параметров для расчета после импутации:", ncol(df_sparsed), "\n")
Sys.time() - time1

time1 <- Sys.time()

# C. Классификация и стандартизация --------------------------------------------
## C1. Классификация ===========================================================
# dobr == cl$Dobrovolsky_Type_groups
# fao  == cl$FAO_Class_groups
cls <- list()
functions_classification <- functions_classification %>% 
    filter(Function %in% colnames(df_imputed))
par_dobr_full <- cls$Dobrovolsky_Type_groups <- functions_classification %>% 
    split(.$Dobrovolsky) %>% 
    map(~pull(.x, Function))

cls$Dobrovolsky_Type_dfs <- cls$Dobrovolsky_Type_groups %>% 
    map(~select_at(df_imputed, .x))

par_fao_full <- cls$FAO_Class_groups <- functions_classification %>% 
    split(.$FAO) %>% 
    map(~pull(.x, Function))
cls$FAO_Class_dfs <- cls$FAO_Class_groups %>% 
    map(~select_at(df_imputed, .x))

## C2. Стандартизация ==========================================================
biome[is.na(biome)] <- "Unknown"
small <- names(table(biome)[table(biome) < 100])
biome[biome %in% small] <- "Other"; rm(small)

# Для каждого параметра эталон считается внутри своего типа экосистемы
# Матрица участки × параметры: 1 = выше порога (эталон: 95-й процентиль в типе экосистемы)
# b <- sapply(Df_final[clean_functional_vars], function(x) {
#     x <- as.numeric(x)
#     x <- (x - min(x)) / (max(x) - min(x))
#     ave(x, biome, FUN = function(v) v >= 0.5 * quantile(v, 0.95)) # threshold порог = 50%
# })
# Не понял для чего нужно, т.к. нигде далее это не используется 
# буквально в следующем же чанке b перезаписывается другим содержимым
# А, теперь понял, далее она в верхнем регистре шла как B 
# Но почему-то все дальше считается на исходных, неимпутированных данных 
# Импутация осталась невостребованной. Исправляю.
B <- sapply(df_imputed, function(x) {
    x <- as.numeric(x)
    x <- (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    ave(x, biome, FUN = function(v) { 
        v >= 0.5 * quantile(v, 0.95, na.rm = TRUE) # threshold порог = 50%
    })
    # для каждого параметра в пределах каждого биома 
    # поиск 95%*treshold и сравнение с этим порогом конкретных значений 
    # Если больше порога, то считаем, что функция выполняется и ставим 1 
    # Если не больше, то считаем, что функция не выполняется и ставим 0
})

# D_mf-cur 1: БЕЗ РАНДОМИЗАЦИИ, от 2 ПАРАМ/ ПОСЛЕДОВАТЕЛЬНО ------------------
## D1.1: Count =====
accumulate <- function(groups) {
    res <- NULL
    done <- NULL # по участкам: средние уже включённых кластеров
    n_before <- 0
    for (g in groups) {
        for (m in seq_along(g)) {
            cur  <- rowMeans(B[, g[1:m], drop = FALSE])   # текущий кластер по участкам
            site <- rowMeans(cbind(done, cur))            # индекс по участкам
            res <- rbind(res, data.frame(n = n_before + m, mf = mean(site),
                                         se = sd(site) / sqrt(length(site))))
        }; rm(m)
        done <- cbind(done, rowMeans(B[, g, drop = FALSE]))
        n_before <- n_before + length(g)
    }; rm(g)
    res$lower <- res$mf - 1.96 * res$se
    res$upper <- res$mf + 1.96 * res$se
    res[res$n >= 2, ]
}

res$mf_cur1 <- rbind(
        accumulate(cls$Dobrovolsky_Type_groups), 
        accumulate(cls$FAO_Class_groups) 
    ) %>% 
    mutate(classification = rep(c("Dobrovolsky", "FAO"), each = nrow(.)/2)) %>% 
    as_tibble()

tmp$b <- rbind( # Границы функциональных групп для пунктирных линий
    tibble(
        boundary = cumsum(lengths(cls$Dobrovolsky_Type_groups))[-length(cls$Dobrovolsky_Type_groups)],
        classification = "Dobrovolsky"
    ),
    tibble(
        boundary = cumsum(lengths(cls$FAO_Class_groups))[-length(cls$FAO_Class_groups)],
        classification = "FAO"
    )
)

## D1.2: Viz ===================================================================
pic$mf_cur1 <- ggplot(res$mf_cur1, aes(n, mf, colour = classification)) +
    geom_vline(data = tmp$b, aes(xintercept = boundary, colour = classification),
               linetype = "dashed", alpha = 0.5, show.legend = FALSE) +
    geom_ribbon(aes(ymin = lower, ymax = upper, group = classification),
                fill = "grey60", alpha = 0.4, colour = NA) +
    geom_line() +
    labs(x = "Number of input parameters", y = "Multifunctionality") +
    theme_classic()
# Хорошо бы сохранять в pdf/svg для векторного качества
custom_save(pic$mf_cur1, "MF_sequential")

# D_mf-cur 2: С РАНДОМИЗАЦИЕЙ, от 2 ПАРАМЕТРОВ ПОСЛЕДОВАТЕЛЬНО -----------------
# Рандомизация: внутри каждого кластера 
# параметры перемешиваются, порядок кластеров прежний
tmp$p <- colMeans(B)
summ <- function(groups, name) { 
    # Накопление: то же, что раньше (среднее внутри кластера, затем между кластерами)
    acc <- function(groups) {
        out <- c(); done <- c()
        for (g in groups) {
            for (m in seq_along(g)) out <- c(out, mean(c(done, mean(tmp$p[g[1:m]]))))
            done <- c(done, mean(tmp$p[g]))
        }
        out
    }
    # R <- 5000
    m <- replicate(5000, acc(lapply(groups, sample)))   # строки: шаги, столбцы: прогоны
    data.frame(n = 1:nrow(m), mf = rowMeans(m),
               lower = apply(m, 1, quantile, 0.025),
               upper = apply(m, 1, quantile, 0.975),
               classification = name)
}
res$mf_cur2 <- rbind( # требуется распараллеливание? Долго считает
    summ(cls$Dobrovolsky_Type_groups, "Dobrovolsky"), 
    summ(cls$FAO_Class_groups, "FAO"))
res$mf_cur2 <- res$mf_cur2[res$mf_cur2$n >= 2, ]

pic$mf_cur2 <- ggplot(res$mf_cur2, aes(n, mf, colour = classification)) +
    geom_vline(data = tmp$b, aes(xintercept = boundary, colour = classification),
               linetype = "dashed", alpha = 0.5, show.legend = FALSE) +
    geom_ribbon(aes(ymin = lower, ymax = upper, group = classification),
                fill = "grey60", alpha = 0.4, colour = NA) +
    geom_line() +
    labs(x = "Number of input parameters", y = "Multifunctionality") +
    theme_classic()
# Хорошо бы сохранять в pdf/svg для векторного качества
custom_save(pic$mf_cur2, "MF_sequential_random")

# D_mf-cur 3: УБЕРЕМ СКОРРЕЛИРОВАННЫЕ ПАРАМЕТРЫ --------------------------------
# повторим на новом наборе данных Вариант 1 и Вариант 2

## D3.0. Убираем из скоррелированных пар по одному параметру ===================
# vars_v3 <- clean_functional_vars
# n_vars <- length(vars_v3)

cor_mat <- mclapply(1:ncol(df_imputed), function(i){
    cor(
        df_imputed[[colnames(df_imputed)[i]]],
        df_imputed[colnames(df_imputed)],
        use = "pairwise.complete.obs",
        method = "spearman"
    ) %>% as.matrix() # %>% `attr<-`("dimnames", NULL)
}, mc.cores = 16) %>% 
    do.call(rbind, .) %>% 
    `colnames<-`(paste0(1:ncol(df_imputed), "__", colnames(df_imputed))) %>% 
    `rownames<-`(colnames(.))
# Диагональ не рассматриваем: корреляция параметра с самим собой
diag(cor_mat) <- 0
## D3.1. Находим все пары с |r| >= 0.7 =========================================
tmp$strng_pairs <- cor_mat %>% 
    as.data.frame() %>% 
    rownames_to_column("id1") %>% 
    as_tibble() %>% 
    pivot_longer(names_to = "id2", values_to = "cor_val", -1) %>% 
    separate(id1, c("id1", "nm1"), "__") %>% 
    separate(id2, c("id2", "nm2"), "__") %>% 
    filter(id1 > 2, abs(cor_val) >= 0.7)

par_corr <- tmp$remove_vars <- tmp$strng_pairs %>% 
    select(nm1, nm2) %>% 
    flatten_chr() %>% 
    table %>% 
    sort %>% 
    `[`(. > 15) %>% # treshold = 15
    names()

df_uncor <- df_imputed %>% 
    select(-all_of(tmp$remove_vars))

# было: Из каждой сильной пары случайно исключаем один параметр (792 pairs)
# cat("Исходно параметров:", length(clean_functional_vars), "\n")
# cat("Сильных корреляционных пар:", nrow(strong_pairs), "\n")
# cat("Удалено параметров:", length(remove_vars), "\n")
# cat("Осталось параметров:", length(clean_functional_vars_v3), "\n")
# стало: убрали переменные, которые скоррелированы с 15+ другими 

## D3.2. Смотрим, что получилось и строим новую матрицу ========================
# Оставляем в каждой группе только не удалённые параметры
# Переделал алгоритм удаления скореллированных и теперь другой результат, не пойму в чем дело
# clean_functional_vars_v3 <- setdiff(colnames(df_imputed), tmp$remove_vars)
par_dobr_uncor <- cls$Dobrovolsky_Type_groups %>% # par_dobr_uncor <- dobr_v3
    map(~str_subset(.x, paste0(tmp$remove_vars, collapse = "|")), negate = T) %>% 
    # Убираем пустые группы, если такие возникли
    keep(~length(.x) > 0)
par_fao_uncor <- cls$FAO_Class_groups %>% 
    map(~str_subset(.x, paste0(tmp$remove_vars, collapse = "|")), negate = T) %>% 
    keep(~length(.x) > 0)

B_uncor <- sapply(select(df_imputed, -all_of(tmp$remove_vars)), function(x) { # B_uncor
    x <- as.numeric(x)
    x <- (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    ave(x, biome, FUN = function(v) {
        v >= 0.5 * quantile(v, 0.95, na.rm = TRUE) # threshold порог = 50%
    })
})

# Доля участков, прошедших порог, для каждого параметра
# (в которых данная функция "реализуется" - проходит порог)
tmp$p_v3 <- colMeans(B_v3, na.rm = TRUE)
## D3.3. Строим рисунки - Далее ничего не работает(( ===========================
# Работаем здесь
# set.seed(1); R <- 1000
### D3.3.1. Без рандомизации #####

# Dobrovolsky
lapply(dobr_v3, function(x){ # x - вектор с названиями параметров, входящих в класс
    res <- numeric()
    for(i in 1:length(x)){
        res <- c(res, mean(as.matrix(select_at(df_imputed, x[1:i])), na.rm = TRUE))
    }
    res
}) %>% 
    flatten_dbl()

mf_dobr <- c()
done <- c()

for (g in dobr_v3) {
    for (m in seq_along(g)) {
        mf_dobr <- c(mf_dobr, mean(c(done, mean(tmp$p_v3[g[1:m]], na.rm = TRUE))))
    }; rm(m)
    done <- c(done, mean(tmp$p_v3[g], na.rm = TRUE))
}; rm(g)

# FAO
mf_fao <- c()
done <- c()

for (g in fao_v3) {
    for (m in seq_along(g)) {
        mf_fao <- c(mf_fao, mean(c(done, mean(tmp$p_v3[g[1:m]]))))
    }; rm(m)
    done <- c(done, mean(tmp$p_v3[g]))
}; rm(g)

d_seq_v3 <- rbind(
    data.frame(
        n = seq_along(mf_dobr),
        mf = mf_dobr,
        classification = "Dobrovolsky"
    ),
    data.frame(
        n = seq_along(mf_fao),
        mf = mf_fao,
        classification = "FAO"
    )
)

### D3.3.2. С рандомизацией ####################################################
# Dobrovolsky
R <- 1000
random_dobr <- matrix(NA, nrow = length(mf_dobr), ncol = R)

for (r in 1:R){
    
    groups_random <- lapply(dobr_v3, sample)
    mf <- c()
    done <- c()
    
    for (g in groups_random) {
        for (m in seq_along(g)) {
            mf <- c(mf, mean(c(done, mean(tmp$p_v3[g[1:m]]))))
        }; rm(m)
        done <- c(done, mean(tmp$p_v3[g]))
    }; rm(g)
    
    random_dobr[, r] <- mf
}; rm(r)# поубирать промежуточные переменные 

# FAO
random_fao <- matrix(NA, nrow = length(mf_fao), ncol = R)

for (r in 1:R) {
    
    groups_random <- lapply(fao_v3, sample)
    mf <- c()
    done <- c()
    
    for (g in groups_random) {
        for (m in seq_along(g)) {
            mf <- c(mf, mean(c(done, mean(tmp$p_v3[g[1:m]]))))
        }; rm(m)
        done <- c(done, mean(tmp$p_v3[g]))
    }; rm(g)
    
    random_fao[, r] <- mf
}; rm(r) # поубирать промежуточные переменные 

d_random_v3 <- rbind(
    data.frame(
        n = seq_along(mf_dobr),
        mf = rowMeans(random_dobr),
        lower = apply(random_dobr, 1, quantile, 0.025),
        upper = apply(random_dobr, 1, quantile, 0.975),
        classification = "Dobrovolsky"
    ),
    data.frame(
        n = seq_along(mf_fao),
        mf = rowMeans(random_fao),
        lower = apply(random_fao, 1, quantile, 0.025),
        upper = apply(random_fao, 1, quantile, 0.975),
        classification = "FAO"
    )
)

### D3.3.3. Новые границы групп ################################################
b_v3 <- rbind(
    data.frame(
        boundary = cumsum(lengths(dobr_v3))[-length(dobr_v3)],
        classification = "Dobrovolsky"
    ),
    data.frame(
        boundary = cumsum(lengths(fao_v3))[-length(fao_v3)],
        classification = "FAO"
    )
)

# Убираем первую точку, как в предыдущих рисунках
d_seq_v3 <- d_seq_v3[d_seq_v3$n >= 2, ]
d_random_v3 <- d_random_v3[d_random_v3$n >= 2, ]

### D3.3.4. Рисунок без рандомизации ###########################################
ggplot(
    d_seq_v3,
    aes(n, mf, colour = classification)
) +
    geom_vline(
        data = b_v3,
        aes(xintercept = boundary, colour = classification),
        linetype = "dashed",
        alpha = 0.5,
        show.legend = FALSE
    ) +
    geom_line(linewidth = 0.8) +
    labs(
        x = "Number of input parameters",
        y = "Multifunctionality"
    ) +
    theme_classic()

# ggsave("plots/MF_v3_uncorrelated_sequential.png")

### D3.3.5. Рисунок с рандомизацией ############################################
ggplot(
    d_random_v3,
    aes(n, mf, colour = classification)
) +
    geom_vline(
        data = b_v3,
        aes(xintercept = boundary, colour = classification),
        linetype = "dashed",
        alpha = 0.5,
        show.legend = FALSE
    ) +
    geom_ribbon(
        aes(
            ymin = lower,
            ymax = upper,
            group = classification
        ),
        fill = "grey60",
        alpha = 0.4,
        colour = NA
    ) +
    geom_line(linewidth = 0.8) +
    labs(
        x = "Number of input parameters",
        y = "Multifunctionality"
    ) +
    theme_classic()

# ggsave("plots/MF_v3_uncorrelated_random.png")

# D_mf-cur 4: БЕЗ КЛАСТЕРОВ ----------------------------------------------------
## D4.1. Фактическая последовательность ========================================
# Порядок — тот, в котором параметры идут в clean_functional_vars_v3 / p_v3
tmp$sequential_curve <- tibble(
    n = seq_len(length(tmp$p_v3)),
    mf = cumsum(tmp$p_v3) / seq_len(length(tmp$p_v3))
)

## D4.2. Рандомизация параметров ===============================================
tmp$random_curves <- matrix(NA, nrow = length(tmp$p_v3), ncol = 1000)
for (i in 1:ncol(tmp$random_curves)) {
    p_random <- sample(tmp$p_v3)
    tmp$random_curves[, i] <- cumsum(p_random) / seq_len(length(tmp$p_v3))
}; rm(i, p_random)

# Средняя и 95% лента всех случайных порядков
tmp$d_all_random <- tibble(
    n = seq_len(length(tmp$p_v3)),
    mf = rowMeans(tmp$random_curves),
    lower = apply(tmp$random_curves, 1, quantile, 0.025),
    upper = apply(tmp$random_curves, 1, quantile, 0.975)
)

# Убираем первую точку, как на предыдущих рисунках
tmp$sequential_curve <- tmp$sequential_curve[tmp$sequential_curve$n >= 2, ]
tmp$d_all_random <- tmp$d_all_random[tmp$d_all_random$n >= 2, ]

## D4.3. Рисунок ===============================================================
pic$mf_cur3 <- ggplot(tmp$d_all_random, aes(n, mf)) +
    geom_ribbon( # 95% случайных последовательностей
        aes(ymin = lower, ymax = upper),
        fill = "grey60",
        alpha = 0.4
    ) +
    geom_line( # Среднее по 1000 случайных последовательностей
        colour = "black",
        linewidth = 0.9
    ) +
    geom_line( # Реальная последовательность параметров в вашем наборе
        data = tmp$sequential_curve,
        aes(n, mf),
        colour = "#00BFC4",
        linewidth = 0.8
    ) +
    labs(
        x = "Number of input parameters",
        y = "Multifunctionality"
    ) +
    theme_classic()

custom_save(pic$mf_cur3, "MF_v3_uncorrelated_all_parameters")

# D_mf-cur 5: 1-20 параметров --------------------------------------------------
R <- 1000
max_n <- 20
# Ошибка: все 4 матрицы не рассчитываются верно, заполняются NA
## D5.1: Dobrovolsky: One cluster ==============================================
dobr_one <- matrix(NA, nrow = 20, ncol = 1000)
for (r in 1:1000) {
    groups_random <- lapply(dobr_v3, sample)
    selected <- c()
    cluster_id <- c()
    # Берём параметры: сначала весь 1-й кластер, затем 2-й и т.д.
    for (i in seq_along(groups_random)) {
        selected <- c(selected, groups_random[[i]])
        cluster_id <- c(cluster_id, rep(i, length(groups_random[[i]])))
    }; rm(i)
    for (n in 1:20) {
        vars_n <- selected[1:n]
        clusters_n <- cluster_id[1:n]
        values_by_cluster <- c()
        for (i in unique(clusters_n)) {
            values_by_cluster <- c(
                values_by_cluster,
                mean(tmp$p_v3[vars_n[clusters_n == i]])
            )
        }; rm(i)
        dobr_one[n, r] <- mean(values_by_cluster)
    }; rm(n)
}; rm(r) # поубирать промежуточные переменные 

## D5.2: Dobrovolsky: All clusters =============================================
dobr_all <- matrix(NA, nrow = 20, ncol = 1000)
for (r in 1:1000) {
    groups_random <- lapply(dobr_v3, sample)
    selected <- c()
    cluster_id <- c()
    k <- 1
    
    # 1 параметр из каждой группы, затем 2-й и т.д.
    while (length(selected) < max_n) {
        for (i in seq_along(groups_random)) {
            if (length(groups_random[[i]]) >= k) {
                selected <- c(selected, groups_random[[i]][k])
                cluster_id <- c(cluster_id, i)
            }
            if (length(selected) == max_n) break
        }
        
        k <- k + 1 # Непонятка:
        # Зачем счетчик по k через while&k+1? 
        # Давайте стандартизируем через for как и все остальное 
    }
    
    for (n in 1:max_n) {
        vars_n <- selected[1:n]
        clusters_n <- cluster_id[1:n]
        values_by_cluster <- c()
        for (i in unique(clusters_n)) {
            values_by_cluster <- c(
                values_by_cluster,
                mean(tmp$p_v3[vars_n[clusters_n == i]])
            )
        }; rm(i)
        
        dobr_all[n, r] <- mean(values_by_cluster)
    }; rm(n)
}; rm(r) # поубирать промежуточные переменные 

## D5.3: FAO: One cluster ======================================================
fao_one <- matrix(NA, nrow = max_n, ncol = R)
for (r in 1:R) {
    groups_random <- lapply(fao_v3, sample)
    selected <- c()
    cluster_id <- c()
    for (i in seq_along(groups_random)) {
        selected <- c(selected, groups_random[[i]])
        cluster_id <- c(cluster_id, rep(i, length(groups_random[[i]])))
    }; rm(i)
    for (n in 1:max_n) {
        vars_n <- selected[1:n]
        clusters_n <- cluster_id[1:n]
        values_by_cluster <- c()
        for (i in unique(clusters_n)) {
            values_by_cluster <- c(
                values_by_cluster,
                mean(tmp$p_v3[vars_n[clusters_n == i]])
            )
        }; rm(i)
        fao_one[n, r] <- mean(values_by_cluster)
    }; rm(n)
}; rm(r) # поубирать промежуточные переменные 

## D5.4: FAO: All clusters =====================================================
fao_all <- matrix(NA, nrow = max_n, ncol = R)
for (r in 1:R) {
    groups_random <- lapply(fao_v3, sample)
    selected <- c()
    cluster_id <- c()
    k <- 1
    while (length(selected) < max_n) {
        for (i in seq_along(groups_random)) {
            if (length(groups_random[[i]]) >= k) {
                selected <- c(selected, groups_random[[i]][k])
                cluster_id <- c(cluster_id, i)
            }
            if (length(selected) == max_n) break
        }; rm(i) # Непонятка:
        # Зачем счетчик по k через while&k+1? 
        # Давайте стандартизируем через for как и все остальное 
        k <- k + 1
    }
    for (n in 1:max_n) {
        vars_n <- selected[1:n]
        clusters_n <- cluster_id[1:n]
        values_by_cluster <- c()
        for (i in unique(clusters_n)) {
            values_by_cluster <- c(
                values_by_cluster,
                mean(p_v3[vars_n[clusters_n == i]])
            )
        }; rm(i)
        fao_all[n, r] <- mean(values_by_cluster)
    }; rm(n)
}; rm(r) # поубирать промежуточные переменные 

## D5.5: таблица для рисунка ===================================================
# пока не воспроихводимо, ничего не рассчиталось в пп.5.1-5.4
d_20 <- rbind(
    data.frame(
        n = 1:max_n,
        mf = rowMeans(dobr_one),
        classification = "Dobrovolsky",
        strategy = "One cluster"
    ),
    data.frame(
        n = 1:max_n,
        mf = rowMeans(dobr_all),
        classification = "Dobrovolsky",
        strategy = "All clusters"
    ),
    data.frame(
        n = 1:max_n,
        mf = rowMeans(fao_one),
        classification = "FAO",
        strategy = "One cluster"
    ),
    data.frame(
        n = 1:max_n,
        mf = rowMeans(fao_all),
        classification = "FAO",
        strategy = "All clusters"
    )
)

## D5.6: Рисунок: линии + дискретная ось X =====================================
pic$mf_cur6 <- ggplot(
    d_20,
    aes(
        x = n,
        y = mf,
        colour = classification,
        shape = strategy,
        group = interaction(classification, strategy)
    )
) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.4) +
    scale_x_continuous(
        breaks = 1:20,
        limits = c(1, 20)
    ) +
    scale_colour_manual(
        values = c(
            "Dobrovolsky" = "#B5651D",
            "FAO" = "#3F6C8C"
        )
    ) +
    scale_shape_manual(
        values = c(
            "One cluster"  = 16,   # кружок
            "All clusters" = 15    # квадрат
        )
    ) +
    labs(
        x = "Number of input parameters",
        y = "Multifunctionality",
        colour = "Classification",
        shape = "Sampling strategy"
    ) +
    theme_classic()

custom_save(pic$mf_cur5, "MF_1_20_cluster_strategies")

# D_mf-cur 6: ВСЕ НЕ СКОРЕЛЛИРОВАННЫЕ ПАРАМЕТРЫ КАК 1-20 параметров ------------

set.seed(1)
R <- 1000

groups_list <- list(Dobrovolsky = dobr_v3, FAO = fao_v3)
max_n <- min(sum(lengths(dobr_v3)), sum(lengths(fao_v3)))

d_all <- NULL

for (cl_name in names(groups_list)) {
    g   <- groups_list[[cl_name]]
    par <- unlist(g, use.names = FALSE)  # параметры
    cl  <- rep(seq_along(g), lengths(g)) # номер группы каждого параметра
    pv  <- tmp$p_v3[par]                 # их доли выше порога
    for (strategy in c("One cluster", "All clusters")) {
        mf <- replicate(R, {
            # случайный ранг параметра внутри своей группы
            rank_in <- ave(runif(length(par)), cl, FUN = rank)
            # порядок отбора параметров
            sel <- if(strategy == "One cluster"){
                    order(cl, rank_in)
                } else {
                    order(rank_in, cl)
                }
            # MF для 1..max_n параметров: среднее по группам средних значений групп
            sapply(1:max_n, function(n){
                mean(tapply(pv[sel[1:n]], cl[sel[1:n]], mean))
            })
        })
        d_all <- rbind(d_all, data.frame(n = 1:max_n, mf = rowMeans(mf),
                                         lower = apply(mf, 1, quantile, 0.025),
                                         upper = apply(mf, 1, quantile, 0.975),
                                         classification = cl_name, strategy = strategy))
    }; rm(strategy)
}; rm(cl_name)

# Все 4 на одном графике
ggplot(d_all, aes(n, mf, colour = classification, linetype = strategy,
                           group = interaction(classification, strategy))) +
    geom_ribbon(aes(ymin = lower, ymax = upper),
                fill = "grey50", alpha = 0.2, colour = NA) +
    geom_line(linewidth = 0.9) +
    scale_x_continuous(breaks = c(1, seq(5, max_n, 5)), limits = c(1, max_n)) +
    scale_colour_manual(values = c("Dobrovolsky" = "#2aa34e", "FAO" = "#2a44a3")) +
    scale_linetype_manual(values = c("One cluster" = "solid", "All clusters" = "dashed")) +
    labs(x = "Number of input parameters", y = "Multifunctionality",
         colour = "Classification", linetype = "Sampling strategy") +
    theme_classic()
# ggsave("plots/MF_all_params_cluster_strategies.png", g_all, width = 9, height = 5, dpi = 300)

# разбиваем на 4 плашки
ggplot(d_all, aes(n, mf, colour = classification)) +
    geom_ribbon(aes(ymin = lower, ymax = upper),
                fill = "grey50", alpha = 0.3, colour = NA) +
    geom_hline(data = d_all[d_all$n == max_n, ], aes(yintercept = mf),
               linetype = "dotted", colour = "grey30") +
    geom_line(linewidth = 0.9) +
    facet_grid(classification ~ strategy) +
    scale_x_continuous(breaks = c(1, seq(10, max_n, 10)), limits = c(1, max_n)) +
    scale_colour_manual(values = c("Dobrovolsky" = "#2aa34e", "FAO" = "#2a44a3")) +
    labs(x = "Number of input parameters", y = "Multifunctionality") +
    theme_classic() +
    theme(legend.position = "none",
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"))
# ggsave("plots/MF_all_params_cluster_strategies_2.png", g_all, width = 10, height = 6, dpi = 300)

# Сравнение.
# E. СРАВНИТЬ МАТЕМАТИЧЕСКИЕ КЛАСТЕРЫ И ЭКСПЕРТНЫЕ -----------------------------
## Step E1.1. МАТЕМАТИЧЕСКАЯ КЛАСТЕРИЗАЦИЯ ПАРАМЕТРОВ ==========================
# Строим иерархическое дерево параметров отдельно для двух наборов: 
#     `all` — все параметры, `v3` — очищенные от сильных корреляций. 
# Расстояние между параметрами \(1-|r|\) по Спирману: 
#     чем сильнее связь (положительная или отрицательная), тем ближе параметры. 
# Матрица `cor_mat` уже посчитана выше, 
# нужно только вернуть единицы на диагональ.
cor_full <- `diag<-`(cor_mat, 1) %>% 
    `colnames<-`(map_chr(colnames(cor_full), ~str_split(.x, "__")[[1]][[2]])) %>% 
    `rownames<-`(colnames(.))
dists <- list(
    all = as.dist(1 - abs(cor_full)),
    v3  = as.dist(1 - abs(cor_full[
        !(colnames(cor_full) %in% tmp$remove_vars),
        !(colnames(cor_full) %in% tmp$remove_vars)
        ]))
)

trees <- lapply(dists, hclust, method = "ward.D2")

if(export){cairo_pdf(
    file = paste0("export/clust_", Sys.Date(), ".pdf"), 
    width = 10, height = 6
)}# par(mfrow = c(1, 2))
plot(trees$all, cex = 0.4, hang = -1, main = "All parameters", xlab = "method = ward.D2", sub = NA)
plot(trees$v3,  cex = 0.5, hang = -1, main = "Uncorrelated (v3)", xlab = "method = ward.D2", sub = NA)
# par(mfrow = c(1, 1))
if(export){dev.off()}

## Step E1.2. ВЫБОР ЧИСЛА КЛАСТЕРОВ ============================================
# Средний силуэт показывает, насколько чётко разделены кластеры: 
# чем ближе к 1, тем лучше. 
# Смотрим значения для 2–20 кластеров в обоих наборах. 
# риентир для сравнения с Добровольским — 10 кластеров (столько у него групп), 
# и ранее вы тоже выбирали 10 по «локтю».
k_range <- 2:20

sil <- sapply(names(trees), function(s) {
    sapply(k_range, function(k) {
        mean(silhouette(cutree(trees[[s]], k), dists[[s]])[, 3])
    })
})
# Куда это записать / экспортировать? :
# round(data.frame(k = k_range, sil), 3)

## Step E1.3. МАТЕМАТИЧЕСКИЕ ГРУППЫ ПАРАМЕТРОВ =================================
# По шкале Kaufman и Rousseeuw средний силуэт кластеров ниже 0.25 означает, 
# что существенной структуры не найдено, а 0.26–0.50 — слабая структура, 
# которая может быть артефактом. Все наши значения ниже этого порога: 
# максимум 0.243 для полного набора при𝑘= 2, и 0.123 для очищенного.
# У нас не получилось четких кластеров. Поэтому выберем искуственные группы. 
# Режем оба дерева на 4 и на 10 кластеров. Для сравнения с FAO берём k = 4 
# (у FAO четыре группы), для сравнения с Добровольским k = 10. 
# Результат лежит в `math$k4$all`, `math$k4$v3`, `math$k10$all`, `math$k10$v3`.
math <- lapply(c(k4 = 4, k10 = 10), function(k) {
    lapply(trees, function(tr) {
        cl <- cutree(tr, k)
        g <- split(names(cl), cl)
        names(g) <- paste0("M", names(g))
        g
    })
})

## Step E2. ТАБЛИЦА СРАВНЕНИЯ РАЗБИЕНИЙ ========================================
# Для каждого набора (all, v3) и каждого k выводим размеры групп, средний 
# силуэт и ARI с экспертными разбиениями. ARI считается nолько по параметрам, 
# которые есть в обоих разбиениях: при полном наборе часть параметров не входит 
# в классификацию Добровольского или FAO и в сравнение не попадает.
expert <- list(
    all = list(
        Dobrovolsky = cls$Dobrovolsky_Type_groups, 
        FAO = cls$FAO_Class_groups),
    v3  = list(Dobrovolsky = dobr_v3, FAO = fao_v3)
)
cmp <- NULL

for (s in c("all", "v3")) { # развернуть на 4 последовательных шага
    for (k in names(math)) {
        
        gm <- math[[k]][[s]]
        lm <- stack(gm)
        k_num <- length(gm)
        row <- data.frame(
            set = s,
            k = k_num,
            group_sizes = paste(sort(lengths(gm), decreasing = TRUE), collapse = ", "),
            silhouette = round(sil[k_range == k_num, s], 3)
        )
        
        for (e in names(expert[[s]])) {
            le <- stack(expert[[s]][[e]])
            common <- intersect(lm$values, le$values)
            row[[paste0("ARI_", e)]] <- round(adjustedRandIndex(
                lm$ind[match(common, lm$values)],
                le$ind[match(common, le$values)]
            ), 3)
        }; rm(e)
        # Не понимаю что происходит, но для второй половины общего цикла тут ничего не считается 
        cmp <- rbind(cmp, row)
    }; rm(k)
}; rm(s)

if(export){
    write.csv(cmp, row.names = FALSE, 
        file = paste0("export/math_vs_expert_clusters_", Sys.Date(), ".csv"))
} else {cmp}

## Step E3. СООТВЕТСТВИЕ МАТЕМАТИЧЕСКИХ ГРУПП И ДОБРОВОЛЬСКОГО =================
# Тепловая карта для пары с самым высоким согласием: все параметры, k = 10 (ward.D2) 
# против Добровольского. Клетка показывает, сколько параметров математической 
# группы (строка) попало в группу Добровольского (столбец). В сравнение попадают 
# только параметры, которые есть в обоих разбиениях.
lm <- stack(math$k10$all)
le <- stack(cls$Dobrovolsky_Type_groups)
common <- intersect(lm$values, le$values)

tab <- as.data.frame(table(
    Math = lm$ind[match(common, lm$values)],
    Dobrovolsky = le$ind[match(common, le$values)]
))

pic$math_e3 <- ggplot(tab, aes(Dobrovolsky, Math, fill = Freq)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(Freq > 0, Freq, ""))) +
    scale_fill_gradient(low = "white", high = "#2a44a3") +
    labs(x = "Dobrovolsky group", y = "Mathematical cluster (k = 10)", fill = "Parameters") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
custom_save(pic$math_e3, "heatmap_math_vs_dobrovolsky")

## Step E4. КРИВЫЕ ДЛЯ ЧЕТЫРЁХ РАЗБИЕНИЙ =======================================
# Тот же расчёт, что в четырёхпанельном рисунке: внутри групп параметры 
# перемешиваются R раз, затем считаются две стратегии (одна группа за раз 
# и максимальный охват групп). Линия — среднее по прогонам, лента — 95% диапазон. 
# Считаем отдельно для всех параметров (`all`) и для очищенных (`v3`), 
# в каждом по четыре разбиения. Число параметров у разбиений разное, 
# поэтому ось X у каждой панели свою длину.
R <- 1000 # Раз уж через переменную, то надо бы задать его глобально раз и навсегда
p_sets <- list(all = colMeans(B), v3 = tmp$p_v3)

groups_sets <- list(
    all = list(#Dobrovolsky = dobr, FAO = fao,
        Dobrovolsky = cls$Dobrovolsky_Type_groups, FAO = cls$FAO_Class_groups,
               # унифицировать cls$Dobrovolsky_Type_groups и dobr:
               # dobr_full, dobr_uncor, fao_full, fao_uncor
               "Math k=10" = math$k10$all, "Math k=4" = math$k4$all),
    v3  = list(Dobrovolsky = dobr_v3, FAO = fao_v3,
               "Math k=10" = math$k10$v3, "Math k=4" = math$k4$v3)
)

d_all <- NULL
step <- 0
pb <- txtProgressBar(min = 0, max = 16 * R, style = 3)
for (s in names(groups_sets)) { # развернуть в сплошной список для прохода одним циклом, без вложенности, а потом ещё и распараллелить
    for (cl_name in names(groups_sets[[s]])) {
        g     <- groups_sets[[s]][[cl_name]]
        par   <- unlist(g, use.names = FALSE)
        cl    <- rep(seq_along(g), lengths(g))
        pv    <- p_sets[[s]][par] # где-то здесь ошибка - NA всплывают
        max_n <- length(par)
        for (strategy in c("One cluster", "All clusters")) {
            mf <- replicate(R, {
                rank_in <- ave(runif(length(par)), cl, FUN = rank)
                sel <- if(strategy == "One cluster"){
                        order(cl, rank_in)
                } else {
                        order(rank_in, cl)
                }
                # step <<- step + 1
                # setTxtProgressBar(pb, step)
                sapply(1:max_n, function(n) mean(tapply(pv[sel[1:n]], cl[sel[1:n]], mean)))
            })
            
            d_all <- rbind(d_all, data.frame(
                set = s, n = 1:max_n, mf = rowMeans(mf),
                lower = apply(mf, 1, quantile, 0.025),
                upper = apply(mf, 1, quantile, 0.975),
                classification = cl_name, strategy = strategy))
        }
    }
}
close(pb)

if(export){
    write.csv(cmp, row.names = FALSE, 
              file = paste0("export/MF_math_vs_expert_curves_", Sys.Date(), ".csv"))
} else {cmp}

## Step E5. РИСУНКИ: ВСЕ ПАРАМЕТРЫ И ОЧИЩЕННЫЕ =================================
# Два рисунка, каждый в сетке «разбиение × стратегия». 
# Пунктирная горизонталь — значение MF при всех параметрах набора.
# d_all <- read.csv("plots/MF_math_vs_expert_curves.csv") - зачем записывать в файл и считывать обратно из файла, перезаписывая переменную тем же содержимым?
cols <- c("Dobrovolsky" = "#2aa34e", "FAO" = "#2a44a3",
          "Math k=10" = "#a61b4b", "Math k=4" = "#7a4fa3")

d_all$classification <- factor(d_all$classification, levels = names(cols))

for (s in names(groups_sets)) {
    # вторая итерация валится с ошибкой
    d_s <- d_all[d_all$set == s & d_all$classification != "Math k=4", ]
    d_s$classification <- droplevels(d_s$classification)
    last <- d_s[d_s$n == ave(d_s$n, d_s$classification, d_s$strategy, FUN = max), ]
    
    pic[[s]] <- ggplot(d_s, aes(n, mf, colour = classification)) +
        geom_ribbon(aes(ymin = lower, ymax = upper),
                    fill = "grey50", alpha = 0.3, colour = NA) +
        geom_hline(data = last, aes(yintercept = mf),
                   linetype = "dotted", colour = "grey30") +
        geom_line(linewidth = 0.9) +
        facet_grid(classification ~ strategy, scales = "free_x") +
        scale_colour_manual(values = cols) +
        labs(x = "Number of input parameters", y = "Multifunctionality") +
        theme_classic() +
        theme(legend.position = "none",
              strip.background = element_blank(),
              strip.text = element_text(face = "bold"))
    custom_save(pic[[s]], paste0("MF_math_vs_expert_", s, "_k10"))
}; rm(s)

## Step E6. КРИВЫЕ ПРИ РАЗНЫХ ПОРОГАХ (Добровольский, очищенный набор) ======
# Для каждого порога считаем долю участков выше порога по каждому параметру, 
# затем R раз случайно перемешиваем параметры внутри групп и считаем две стратегии: 
# «One cluster» (группы по очереди) 
# и «All clusters» (по одному параметру из каждой группы по кругу).
thr_levels <- c(0.2, 0.35, 0.5, 0.65, 0.8)

# Параметры и номера групп Добровольского (очищенный набор)
par   <- unlist(dobr_v3, use.names = FALSE)
cl    <- rep(seq_along(dobr_v3), lengths(dobr_v3))
max_n <- length(par)
d_thr <- NULL
step  <- 0
pb    <- txtProgressBar(min = 0, max = length(thr_levels) * 2 * R, style = 3)
for (th in thr_levels) { # развернуть иерархию в сплошной цикл
    # Доля участков выше порога для каждого параметра (эталон: 95-й процентиль в типе экосистемы)
    pv <- colMeans(sapply(df_imputed[par], function(x) {
        x <- as.numeric(x)
        x <- (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
        ave(x, biome, FUN = function(v) v >= th * quantile(v, 0.95, na.rm = TRUE))
    }), na.rm = TRUE)
    
    for (strategy in c("One cluster", "All clusters")) {
        
        # R случайных кривых; строки: число параметров, столбцы: прогоны
        mf <- replicate(R, {
            
            # Случайный ранг каждого параметра внутри его группы
            rank_in <- ave(runif(max_n), cl, FUN = rank)
            
            # Порядок отбора: по группам или по рангам внутри групп
            sel <- if (strategy == "One cluster") order(cl, rank_in) else order(rank_in, cl)
            
            # Прогресс-бар
            step <<- step + 1
            setTxtProgressBar(pb, step)
            
            # MF для 1..max_n параметров: среднее по группам средних значений групп
            sapply(1:max_n, function(n) mean(tapply(pv[sel[1:n]], cl[sel[1:n]], mean)))
        })
        
        # Среднее по прогонам и 95% диапазон
        d_thr <- rbind(d_thr, data.frame(
            n = 1:max_n, mf = rowMeans(mf),
            lower = apply(mf, 1, quantile, 0.025),
            upper = apply(mf, 1, quantile, 0.975),
            threshold = factor(th), strategy = strategy))
    }; rm(strategy)
}; rm(th)
close(pb)

## Step E7. РИСУНОК: ПОРОГИ × СТРАТЕГИИ ========================================
# Две панели по стратегиям. Цвет линии и ленты показывает порог: чем темнее, тем он выше.
# Зелёная шкала от светлого (низкий порог) к тёмному (высокий)
cols_thr <- setNames(c("#a1d99b", "#74c476", "#2aa34e", "#00682f", "#003d1c"),
                     levels(d_thr$threshold)) # Заменить на scale_fill_gradient

pic$math_e7_g_thr <- ggplot(d_thr, aes(n, mf, colour = threshold, fill = threshold)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA) +  # 95% диапазон
    geom_line(linewidth = 0.9) +                                               # среднее по прогонам
    facet_wrap(~ strategy) +                                                   # панель на стратегию
    scale_colour_manual(values = cols_thr) +
    scale_fill_manual(values = cols_thr) +
    scale_x_continuous(breaks = c(1, seq(10, max_n, 10)), limits = c(1, max_n)) +
    labs(x = "Number of input parameters", y = "Multifunctionality",
         colour = "Threshold", fill = "Threshold") +
    theme_classic() +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))

custom_save(pic$math_e7_g_thr, "MF_dobrovolsky_v3_thresholds")
## Step E8. Missed? ============================================================
## Step E9. СОХРАНЯЕМ ВСЕ СЛУЧАЙНЫЕ КРИВЫЕ =====================================
# Тот же расчёт, что в `curves_math`, но вместо среднего и ленты 
# сохраняем все R кривых целиком: для каждого набора, разбиения и стратегии 
# получается матрица (строки: число параметров, столбцы: прогоны). 
# Этот chunk заменяет `curves_math`: при том же `set.seed(1)` кривые получаются те же.
# Доли участков выше порога для каждого параметра
p_sets <- list(all = colMeans(B), v3 = tmp$p_v3)
# Разбиения параметров на группы
groups_sets <- list(
    all = list(Dobrovolsky = cls$Dobrovolsky_Type_groups, FAO = cls$FAO_Class_groups,
               "Math k=10" = math$k10$all, "Math k=4" = math$k4$all),
    v3  = list(Dobrovolsky = dobr_v3, FAO = fao_v3,
               "Math k=10" = math$k10$v3, "Math k=4" = math$k4$v3)
)

runs <- list()
step <- 0
pb <- txtProgressBar(min = 0, max = 16 * R, style = 3)
for (s in names(groups_sets)) { # развернуть три цикла в один общий прогон
    for (cl_name in names(groups_sets[[s]])) {
        # Параметры, номер группы каждого параметра, их доли выше порога
        g     <- groups_sets[[s]][[cl_name]]
        par   <- unlist(g, use.names = FALSE)
        cl    <- rep(seq_along(g), lengths(g))
        pv    <- p_sets[[s]][par]
        max_n <- length(par)
        for (strategy in c("One cluster", "All clusters")) {
            # R случайных кривых; ключ "набор|разбиение|стратегия"
            runs[[paste(s, cl_name, strategy, sep = "|")]] <- replicate(R, {
                rank_in <- ave(runif(max_n), cl, FUN = rank)
                sel <- if (strategy == "One cluster") order(cl, rank_in) else order(rank_in, cl)
                step <<- step + 1 # PB
                setTxtProgressBar(pb, step) # PB
                sapply(1:max_n, function(n) mean(tapply(pv[sel[1:n]], cl[sel[1:n]], mean)))
            })
        }; rm(strategy)
    }; rm(cl_name)
}; rm(s)
close(pb)

## Step E10. МЕТРИКА A: КОГДА ПОКАЗАТЕЛЬ СТАБИЛЕН ==============================
# Для каждого числа параметров \(n\) смотрим, в какой доле прогонов MF отличается 
# от значения при всех параметрах не больше чем на эпсилон. 
# Точка стабилизации `n_star` — наименьшее \(n\), начиная с которого эта доля 
# не меньше 95% и больше не падает ниже.
eps_levels <- c(0.02, 0.05)
res_A <- NULL
for (key in names(runs)) {
    mf <- runs[[key]]
    # Значение MF при всех параметрах (одинаково во всех прогонах)
    final <- tail(mf[, 1], 1)
    # Разбираем ключ "набор|разбиение|стратегия" на три части
    info <- unlist(strsplit(key, "|", fixed = TRUE))
    set_name      <- head(info, 1)
    class_name    <- head(tail(info, 2), 1)
    strategy_name <- tail(info, 1)
    for (eps in eps_levels) {
        browser()
        # Условие: доля прогонов в пределах eps от итогового значения не меньше 95%
        ok <- rowMeans(abs(mf - final) <= eps) >= 0.95
        # Первое n, начиная с которого условие выполняется до конца кривой
        n_star <- min(which(rev(cumprod(rev(ok))) == 1))
        res_A <- rbind(res_A, data.frame(
            set = set_name, classification = class_name, strategy = strategy_name,
            eps = eps, n_total = nrow(mf), n_star = n_star))
    }#; rm(eps)
}#; rm(key)

res_A$pct_of_total <- round(100 * res_A$n_star / res_A$n_total)
res_A <- res_A[order(res_A$set, res_A$eps, res_A$classification, res_A$strategy), ]
if(export){
    write.csv(res_A, paste0("export/metric_A_stabilization_", Sys.Date(), ".csv"), row.names = FALSE)
} else {
    res_A
}

## Step E11. МЕТРИКА B: НАСКОЛЬКО РАЗЛИЧАЕТСЯ РАЗБРОС СТРАТЕГИЙ ================
# Сравниваем разброс MF между прогонами (стандартное отклонение) 
# у стратегий «One cluster» и «All clusters». Показываем отношение разбросов 
# (больше 1 значит, что «One cluster» менее стабильна) при \(n\) = 5, 10, 20 
# и в среднем по всей кривой. Интервалы получены бутстрепом: 
# 500 раз пересэмплируем прогоны.
n_fix <- c(5, 10, 20)
res_B <- NULL

for (s in names(groups_sets)) {
    for (cl_name in names(groups_sets[[s]])) {
        one_c <- runs[[paste(s, cl_name, "One cluster",  sep = "|")]]
        all_c <- runs[[paste(s, cl_name, "All clusters", sep = "|")]]
        # Отношение разбросов при фиксированных n
        for (n in n_fix) {
            est <- sd(one_c[n, ]) / sd(all_c[n, ])
            bt  <- replicate(500, { i <- sample(R, R, TRUE); sd(one_c[n, i]) / sd(all_c[n, i]) })
            res_B <- rbind(res_B, data.frame(
                set = s, classification = cl_name, where = paste0("n = ", n),
                ratio = est, lo = quantile(bt, 0.025), hi = quantile(bt, 0.975)))
        }; rm(n)
        # Отношение среднего разброса по всей кривой
        est <- mean(apply(one_c, 1, sd)) / mean(apply(all_c, 1, sd))
        bt  <- replicate(500, {
            i <- sample(R, R, TRUE)
            mean(apply(one_c[, i], 1, sd)) / mean(apply(all_c[, i], 1, sd))
        })
        res_B <- rbind(res_B, data.frame(
            set = s, classification = cl_name, where = "mean over curve",
            ratio = est, lo = quantile(bt, 0.025), hi = quantile(bt, 0.975)))
    }; rm(cl_name)
}; rm(s)

rownames(res_B) <- NULL
res_B[, c("ratio", "lo", "hi")] <- round(res_B[, c("ratio", "lo", "hi")], 2)
if(export){
    write.csv(res_B, paste0("export/metric_B_spread_ratio_", Sys.Date(), ".csv"), row.names = FALSE)
} else {res_B}

## Step E12.1. МЕТРИКА C: ПРОВЕРКА «ЁЛОЧКИ» ====================================
# Для стратегии «One cluster» сравниваем изменение разброса на шаге, 
# где входит новая группа, с изменением на обычных шагах внутри группы (`jump`): 
# положительное значение значит, что вход новой группы в среднем расширяет ленту. 
# Интервал считается бутстрепом по прогонам. Для «All clusters» показываем долю 
# шагов с ростом разброса после того, как все группы уже вошли в расчёт.
res_C <- NULL # Вторая половина цикла падает с ошибкой
for (s in names(groups_sets)) { # распластать в единый цикл, распараллелить
    for (cl_name in names(groups_sets[[s]])) {
        sizes    <- lengths(groups_sets[[s]][[cl_name]])
        K        <- length(sizes)
        boundary <- cumsum(sizes)[-K]      # шаги, после которых входит новая группа
        one_c  <- runs[[paste(s, cl_name, "One cluster",  sep = "|")]]
        all_c  <- runs[[paste(s, cl_name, "All clusters", sep = "|")]]
        within <- setdiff(1:(nrow(one_c) - 1), boundary)   # обычные шаги внутри групп
        # Изменение разброса на входе новой группы минус на обычных шагах
        d_one <- diff(apply(one_c, 1, sd))
        est   <- mean(d_one[boundary]) - mean(d_one[within])
        bt    <- replicate(500, {
            i <- sample(R, R, TRUE)
            d <- diff(apply(one_c[, i], 1, sd))
            mean(d[boundary]) - mean(d[within])
        })
        # All clusters: доля шагов с ростом разброса после входа всех групп
        d_all <- diff(apply(all_c, 1, sd))
        res_C <- rbind(res_C, data.frame(
            set = s, classification = cl_name, n_groups = K,
            jump = est, lo = quantile(bt, 0.025), hi = quantile(bt, 0.975),
            share_growth_all = mean(d_all[K:length(d_all)] > 0)))
    }; rm(cl_name)
}; rm(s)
rownames(res_C) <- NULL
res_C[, c("jump", "lo", "hi", "share_growth_all")] <-
    round(res_C[, c("jump", "lo", "hi", "share_growth_all")], 3)
if(export){
    write.csv(res_C, paste0("export/metric_C_tree_effect_", Sys.Date(), ".csv"), row.names = FALSE)
} else {res_C}

## Step E12.2. ОЦЕНИМ ИЗМЕНЕНИЯ ДЛЯ РАЗНЫХ ПОРОГОВ =============================
thr_levels <- c(0.2, 0.35, 0.5, 0.65, 0.8)
eps_levels <- c(0.02, 0.05)

par      <- unlist(dobr_v3, use.names = FALSE)
cl       <- rep(seq_along(dobr_v3), lengths(dobr_v3))
max_n    <- length(par)
K        <- length(dobr_v3)
boundary <- cumsum(lengths(dobr_v3))[-K]
within   <- setdiff(1:(max_n - 1), boundary)
res_thr <- NULL
pb <- txtProgressBar(min = 0, max = length(thr_levels) * 2 * R, style = 3)
step <- 0
for (th in thr_levels) {
    pv <- colMeans(sapply(df_imputed[par], function(x) {
        x <- as.numeric(x)
        x <- (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
        ave(x, biome, FUN = function(v) v >= th * quantile(v, 0.95, na.rm = TRUE))
    }), na.rm = TRUE)
    
    mf_list <- list()
    for (strategy in c("One cluster", "All clusters")) {
        mf_list[[strategy]] <- replicate(R, {
            rank_in <- ave(runif(max_n), cl, FUN = rank)
            sel <- if (strategy == "One cluster") order(cl, rank_in) else order(rank_in, cl)
            step <<- step + 1
            setTxtProgressBar(pb, step)
            sapply(1:max_n, function(n) mean(tapply(pv[sel[1:n]], cl[sel[1:n]], mean)))
        })
    }; rm(strategy)
    
    # Метрика A: n_star для обеих стратегий
    for (strategy in names(mf_list)) {
        mf    <- mf_list[[strategy]]
        final <- tail(mf[, 1], 1)
        for (eps in eps_levels) {
            ok <- rowMeans(abs(mf - final) <= eps) >= 0.95
            idx <- which(rev(cumprod(rev(ok))) == 1)
            n_star <- if (length(idx) == 0) NA_integer_ else min(idx)
            res_thr <- rbind(res_thr, data.frame(
                threshold = th, strategy = strategy, metric = paste0("n_star eps=", eps),
                value = n_star, lo = NA, hi = NA))
        }; rm(eps)
    }; rm(strategy)
    # Непонятки: Где метрика B?
    # Метрика C: jump для "One cluster"
    one_c <- mf_list[["One cluster"]]
    d_one <- diff(apply(one_c, 1, sd))
    est   <- mean(d_one[boundary]) - mean(d_one[within])
    bt    <- replicate(500, {
        i <- sample(R, R, TRUE)
        d <- diff(apply(one_c[, i], 1, sd))
        mean(d[boundary]) - mean(d[within])
    })
    res_thr <- rbind(res_thr, data.frame(
        threshold = th, strategy = "One cluster", metric = "jump",
        value = est, lo = quantile(bt, 0.025), hi = quantile(bt, 0.975)))
    
    # Доля шагов с ростом разброса для "All clusters" после входа всех групп
    d_all <- diff(apply(mf_list[["All clusters"]], 1, sd))
    res_thr <- rbind(res_thr, data.frame(
        threshold = th, strategy = "All clusters", metric = "share_growth_all",
        value = mean(d_all[K:length(d_all)] > 0), lo = NA, hi = NA))
}; rm(th)

rownames(res_thr) <- NULL
res_thr[, c("value", "lo", "hi")] <- round(res_thr[, c("value", "lo", "hi")], 3)
if(export){
    write.csv(res_thr, paste0("export/metric_thresholds_", Sys.Date(), ".csv"), row.names = FALSE)
} else {res_thr}

## Step E13. НУЛЕВАЯ МОДЕЛЬ: СЛУЧАЙНЫЕ ГРУППЫ ПАРАМЕТРОВ =======================
# Проверяем, связаны ли наши результаты со смыслом групп или следуют из самой схемы расчёта. 
# Для каждой экспертной классификации (Добровольский, FAO) 
# параметры очищенного набора N_null раз случайно перераспределяются по группам 
# тех же размеров, а затем пересчитываются три метрики: 
# n_star при ε = 0.05 для обеих стратегий, отношение разбросов в среднем по кривой 
# (метрика B) и jump (метрика C). Если jump положителен и у случайных групп, 
# «ёлочка» — свойство схемы «группа за группой», а не классификации. 
# Если отношение разбросов у экспертных групп лежит за пределами 95% нулевого 
# распределения, экспертные группы действительно объединяют параметры, 
# описывающие одну функцию. Чтобы сравнение было честным, наблюдаемые значения 
# пересчитываются той же функцией и с тем же числом прогонов R_null.
N_null <- 200   # число случайных разбиений
R_null <- 1000   # прогонов на одно разбиение (в основном расчёте 1000)
eps    <- 0.05

# Кривые MF для одного разбиения: матрица (число параметров x прогоны)
curves <- function(groups, pv, strategy, R) {
    par   <- unlist(groups, use.names = FALSE)
    cl    <- rep(seq_along(groups), lengths(groups))
    pv    <- pv[par]
    max_n <- length(par)
    replicate(R, {
        rank_in <- ave(runif(max_n), cl, FUN = rank)
        sel <- if (strategy == "One cluster") order(cl, rank_in) else order(rank_in, cl)
        sapply(1:max_n, function(n) mean(tapply(pv[sel[1:n]], cl[sel[1:n]], mean)))
    })
}
# Три метрики для одного разбиения
metrics <- function(groups, pv, R) {
    one_c <- curves(groups, pv, "One cluster",  R)
    all_c <- curves(groups, pv, "All clusters", R)
    
    n_star <- function(mf) {
        final <- tail(mf[, 1], 1)
        ok  <- rowMeans(abs(mf - final) <= eps) >= 0.95
        min(which(rev(cumprod(rev(ok))) == 1))
    }
    
    sizes    <- lengths(groups)
    boundary <- cumsum(sizes)[-length(sizes)]
    within   <- setdiff(1:(nrow(one_c) - 1), boundary)
    d_step   <- diff(apply(one_c, 1, sd))
    
    c(n_star_all = n_star(all_c),
      n_star_one = n_star(one_c),
      sd_ratio   = mean(apply(one_c, 1, sd)) / mean(apply(all_c, 1, sd)),
      jump       = mean(d_step[boundary]) - mean(d_step[within]))
}
# Случайное разбиение с теми же размерами групп
random_groups <- function(groups) {
    par   <- sample(unlist(groups, use.names = FALSE))
    sizes <- lengths(groups)
    split(par, rep(seq_along(sizes), sizes))
}
expert_v3 <- list(Dobrovolsky = dobr_v3, FAO = fao_v3)
null_res <- NULL
obs_res  <- NULL
library(future.apply)
for (cl_name in names(expert_v3)) {
    g <- expert_v3[[cl_name]]
    cat("\n", cl_name, ": наблюдаемые значения...\n")
    # Наблюдаемые значения с тем же R_null
    obs <- metrics(g, tmp$p_v3, R_null)
    obs_res <- rbind(obs_res, data.frame(classification = cl_name, t(obs)))
    # Нулевое распределение (параллельно)
    # чрезвычайно долго! очень надо распараллелить
    # Не считает! Выдает Inf, NaN
    cat(cl_name, ": нулевая модель,", N_null, "разбиений...\n")
    null_list <- future_lapply(seq_len(N_null), function(i) {
        metrics(random_groups(g), tmp$p_v3, R_null)
    }, future.seed = TRUE)
    null_res <- rbind(null_res,
        data.frame(classification = cl_name, do.call(rbind, null_list)))
}; rm(cl_name)

# Сводная таблица: наблюдаемое значение, 95% нулевого распределения, p
# p — доля случайных разбиений, давших значение не меньше наблюдаемого
# (для n_star_all — не больше, т.к. там выгоднее меньшие значения)
summ_null <- NULL
for (cl_name in names(expert_v3)) {
    # Не считает! Выдает Inf, NaN
    nr <- null_res[null_res$classification == cl_name, ]
    ob <- obs_res[obs_res$classification == cl_name, ]
    for (m in c("n_star_all", "n_star_one", "sd_ratio", "jump")) {
        x <- nr[[m]]
        p <- if (m == "n_star_all") (sum(x <= ob[[m]]) + 1) / (length(x) + 1)
        else                   (sum(x >= ob[[m]]) + 1) / (length(x) + 1)
        summ_null <- rbind(summ_null, data.frame(
            classification = cl_name, metric = m,
            observed = round(ob[[m]], 3),
            null_mean = round(mean(x), 3),
            null_lo   = round(quantile(x, 0.025), 3),
            null_hi   = round(quantile(x, 0.975), 3),
            p = round(p, 3)))
    }; rm(m)
}; rm(cl_name)
rownames(summ_null) <- NULL
if(export){
    write.csv(null_res, paste0("export/null_model_all_runs_", Sys.Date(), ".csv"), row.names = FALSE)
    write.csv(summ_null, paste0("export/null_model_summary_", Sys.Date(), ".csv"), row.names = FALSE)
} else {null_res;summ_null}

# Рисунок: нулевые распределения и наблюдаемые значения
null_long <- pivot_longer(null_res, -classification,
                          names_to = "metric", values_to = "value")
obs_long  <- pivot_longer(obs_res, -classification,
                          names_to = "metric", values_to = "value")

pic$math_e13_g_null <- ggplot(null_long, aes(value)) +
    geom_histogram(bins = 30, fill = "grey70", colour = "white") +
    geom_vline(data = obs_long, aes(xintercept = value),
               colour = "#a61b4b", linewidth = 1) +
    facet_grid(classification ~ metric, scales = "free") +
    labs(x = "Metric value", y = "Number of random groupings") +
    theme_classic() +
    theme(strip.background = element_blank(),
          strip.text = element_text(face = "bold"))

custom_save(pic$math_e13_g_null, "null_model_distributions")

within_sd <- function(groups) mean(sapply(groups, function(g) if (length(g) > 1) sd(tmp$p_v3[g]) else NA), na.rm = TRUE)
# Убрать функцию из глобального окружения в цикл
# Доработать функцию, сейчас всегда выдает NaN
for (cl_name in names(expert_v3)) {
    g   <- expert_v3[[cl_name]]
    obs <- within_sd(g)
    nul <- replicate(1000, within_sd(random_groups(g)))
    cat(cl_name, ": observed =", round(obs, 3),
        "| null =", round(mean(nul), 3),
        "(", round(quantile(nul, 0.025), 3), "–", round(quantile(nul, 0.975), 3), ")",
        "| p (obs lower) =", round(mean(nul <= obs), 3), "\n")
}

## Step E14. УСТОЙЧИВОСТЬ К СЛУЧАЙНОМУ ВЫБОРУ В КОРРЕЛЯЦИОННОМ ФИЛЬТРЕ =========
# Из каждой пары параметров с  ∣r∣≥0.7 один параметр удаляется случайно, 
# поэтому очищенный набор зависит от set.seed(1). Повторяем фильтр N_filter раз 
# с разными seed и для каждого варианта пересчитываем число оставшихся параметров, 
# n_star (ε = 0.02 и 0.05) для обеих стратегий, отношение разбросов и jump. 
# Если разброс метрик между вариантами мал по сравнению с различием стратегий, 
# выводы не зависят от того, какие именно параметры остались после фильтра.
library(progressr) # унифицировать прогресс-бары
handlers("txtprogressbar")
N_filter <- 50    # число вариантов фильтра
R_filter <- 200   # прогонов на один вариант
p_full <- colMeans(B)   # доли участков выше порога для всех параметров

# Фильтр: из каждой сильной пары случайно удаляем один параметр (как в cortest)
run_filter <- function(seed) {
    set.seed(seed)
    rm_vars <- character(0)
    for (i in seq_len(nrow(strong_pairs))) {
        v1 <- colnames(cor_mat)[strong_pairs[i, 1]]
        v2 <- colnames(cor_mat)[strong_pairs[i, 2]]
        if (!v1 %in% rm_vars && !v2 %in% rm_vars) rm_vars <- c(rm_vars, sample(c(v1, v2), 1))
    }; rm(i, v1, v2)
    setdiff(clean_functional_vars, rm_vars)
}

# Метрики для одного разбиения: n_star при двух eps, sd_ratio, jump
metrics_filter <- function(groups, pv, R) {
    one_c <- curves(groups, pv, "One cluster",  R)
    all_c <- curves(groups, pv, "All clusters", R)
    
    n_star <- function(mf, eps) {
        final <- tail(mf[, 1], 1)
        ok  <- rowMeans(abs(mf - final) <= eps) >= 0.95
        min(which(rev(cumprod(rev(ok))) == 1))
    }
    
    sizes    <- lengths(groups)
    boundary <- cumsum(sizes)[-length(sizes)]
    within   <- setdiff(1:(nrow(one_c) - 1), boundary)
    d_step   <- diff(apply(one_c, 1, sd))
    
    c(n_params     = sum(sizes),
      n_star_all05 = n_star(all_c, 0.05),
      n_star_one05 = n_star(one_c, 0.05),
      n_star_all02 = n_star(all_c, 0.02),
      n_star_one02 = n_star(one_c, 0.02),
      sd_ratio     = mean(apply(one_c, 1, sd)) / mean(apply(all_c, 1, sd)),
      jump         = mean(d_step[boundary]) - mean(d_step[within]))
}

filter_res <- with_progress({
    prog <- progressor(steps = N_filter)
    future_lapply(seq_len(N_filter), function(seed) {
        vars <- run_filter(seed)
        out <- NULL
        for (cl_name in c("Dobrovolsky", "FAO")) {
            g0 <- if (cl_name == "Dobrovolsky") dobr else fao
            g  <- lapply(g0, function(x) intersect(x, vars))
            g  <- g[lengths(g) > 0]
            out <- rbind(out, data.frame(seed = seed, classification = cl_name,
                                         t(metrics_filter(g, p_full, R_filter))))
        }
        prog()
        out
    }, future.seed = TRUE)
})
filter_res <- do.call(rbind, filter_res)

# Сводка: медиана и диапазон по вариантам фильтра
summ_filter <- filter_res %>%
    pivot_longer(-c(seed, classification), names_to = "metric", values_to = "value") %>%
    group_by(classification, metric) %>%
    summarise(median = median(value),
              min = min(value), max = max(value),
              lo = quantile(value, 0.025), hi = quantile(value, 0.975),
              .groups = "drop") %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))

# summ_filter: "plots/filter_robustness_summary.csv"
# filter_res: "plots/filter_robustness_all.csv"

## Step E15. КОРРЕЛЯЦИИ МЕЖДУ ФУНКЦИЯМИ ========================================
# Для каждого участка считаем «выполнение функции» — долю её параметров 
# выше порога (среднее по строкам матрицы B внутри группы). 
# Между функциями считаем ранговую корреляцию Спирмена по всем участкам: 
# положительные значения означают синергию, отрицательные — компромисс. 
# Дополнительно сравниваем среднюю ∣r∣ между параметрами внутри одной функции 
# и между разными функциями и проверяем это отношение 
# на 1000 случайных разбиениях тех же размеров.
expert_v3 <- list(Dobrovolsky = dobr_v3, FAO = fao_v3)
### E15.1. Корреляции между функциями на уровне участков #######################
fun_cor <- list()
fun_summary <- NULL

for (cl_name in names(expert_v3)) {
    g <- expert_v3[[cl_name]]
    scores <- sapply(g, function(v) rowMeans(B[, v, drop = FALSE]))
    r <- cor(scores, method = "spearman")
    fun_cor[[cl_name]] <- r
    
    r_off <- r[upper.tri(r)]
    fun_summary <- rbind(fun_summary, data.frame(
        classification  = cl_name,
        n_functions     = ncol(r),
        mean_abs_r      = round(mean(abs(r_off)), 3),
        max_abs_r       = round(max(abs(r_off)), 3),
        share_negative  = round(mean(r_off < 0), 3),     # доля компромиссов
        share_strong    = round(mean(abs(r_off) >= 0.5), 3)
    ))
}
fun_summary

### E15.2. Корреляции параметров внутри и между функциями + нулевая модель #####
cmp_r <- function(groups) {
    lab <- rep(names(groups), lengths(groups))
    v   <- unlist(groups, use.names = FALSE)
    a   <- abs(cor_full[v, v])
    same <- outer(lab, lab, "==")
    up   <- upper.tri(a)
    c(within = mean(a[same & up]), between = mean(a[!same & up]))
}

wb_summary <- NULL
for (cl_name in names(expert_v3)) {
    g   <- expert_v3[[cl_name]]
    obs <- cmp_r(g)
    nul <- t(replicate(1000, {
        rg <- random_groups(g); names(rg) <- names(g); cmp_r(rg)
    }))
    ratio_obs <- obs["within"] / obs["between"]
    ratio_nul <- nul[, "within"] / nul[, "between"]
    wb_summary <- rbind(wb_summary, data.frame(
        classification = cl_name,
        within_abs_r   = round(obs["within"], 3),
        between_abs_r  = round(obs["between"], 3),
        ratio          = round(ratio_obs, 2),
        null_ratio     = round(mean(ratio_nul), 2),
        null_lo        = round(quantile(ratio_nul, 0.025), 2),
        null_hi        = round(quantile(ratio_nul, 0.975), 2),
        p              = round((sum(ratio_nul >= ratio_obs) + 1) / 1001, 3)
    ))
}
rownames(wb_summary) <- NULL
# write.csv(fun_summary, "plots/function_correlations_summary.csv", row.names = FALSE)
# write.csv(wb_summary,  "plots/within_between_correlations.csv",   row.names = FALSE)

### E15.3. Рисунок: нижний треугольник, функции упорядочены по сходству ########
for (cl_name in names(fun_cor)) {
    r   <- fun_cor[[cl_name]]
    ord <- hclust(as.dist(1 - r), method = "average")$order
    r   <- r[ord, ord]
    lv  <- colnames(r)
    
    d_r <- as.data.frame(as.table(r))
    names(d_r) <- c("f1", "f2", "r")
    d_r$f1 <- factor(d_r$f1, levels = lv)
    d_r$f2 <- factor(d_r$f2, levels = rev(lv))
    d_r <- d_r[as.integer(d_r$f1) < match(d_r$f2, lv), ]   # без диагонали и верхнего треугольника
    
    g_r <-     ggplot(d_r, aes(f1, f2, fill = r)) +
        geom_tile(colour = "white", linewidth = 0.6) +
        geom_text(aes(label = sprintf("%.2f", r),
                      colour = abs(r) > 0.5), size = 3.4, show.legend = FALSE) +
        scale_colour_manual(values = c(`FALSE` = "grey20", `TRUE` = "white")) +
        scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac",
                             midpoint = 0, limits = c(-1, 1), name = "Spearman r") +
        labs(x = NULL, y = NULL, title = cl_name) +
        coord_equal() +
        theme_minimal(base_size = 12) +
        theme(panel.grid = element_blank(),
              axis.text.x = element_text(angle = 40, hjust = 1),
              plot.title = element_text(face = "bold"))
    print(g_r)
    # ggsave(paste0("plots/function_correlations_", cl_name, ".png"),
    #        g_r, width = 7.5, height = 6.5, dpi = 300)
}
# export -----------------------------------------------------------------------
save.image("tmp/tmp.RData")
Sys.time() - time0


    