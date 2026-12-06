export <- F
# A. initial -----------------------------------------------------------------
set.seed(1)
# backup_kse <- readRDS("tmp/backup_kse_2026-12-04.RDS")
# library(future.apply)
suppressPackageStartupMessages({
    library(mice)
    library(parallel)
    library(progress)
    library(tidyverse)
})

custom_save <- function(pp, nm){ 
    if(export){ # Хорошо бы сохранять в pdf/svg для векторного качества
        ggsave(paste0("export/", nm, "_", Sys.Date(), ".png"), 
               pp, width = 8, height = 5, dpi = 300)
    } else {pp}# Хорошо бы сохранять в pdf/svg для векторного качества
}

res <- list()
tmp <- list()
pic <- list()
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

# C. Классификация и стандартизация ------------------------------------------
## C1. Классификация =====
# dobr == cl$Dobrovolsky_Type_groups
# fao  == cl$FAO_Class_groups
cls <- list()
functions_classification <- functions_classification %>% 
    filter(Function %in% colnames(df_imputed))
cls$Dobrovolsky_Type_groups <- functions_classification %>% 
    split(.$Dobrovolsky) %>% 
    map(~pull(.x, Function))
cls$Dobrovolsky_Type_dfs <- cls$Dobrovolsky_Type_groups %>% 
    map(~select_at(df_imputed, .x))

cls$FAO_Class_groups <- functions_classification %>% 
    split(.$FAO) %>% 
    map(~pull(.x, Function))
cls$FAO_Class_dfs <- cls$FAO_Class_groups %>% 
    map(~select_at(df_imputed, .x))

## C2. Стандартизация =====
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
B <-  sapply(df_imputed, function(x) {
    x <- as.numeric(x)
    x <- (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    ave(x, biome, FUN = function(v) { 
        v >= 0.5 * quantile(v, 0.95, na.rm = TRUE) # threshold порог = 50%
    }) 
})


# D_mf-cur 1: БЕЗ РАНДОМИЗАЦИИ, от 2 ПАРАМ/ ПОСЛЕДОВАТЕЛЬНО --------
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
## D1.2: Viz ======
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

# D_mf-cur 2: С РАНДОМИЗАЦИЕЙ, от 2 ПАРАМЕТРОВ ПОСЛЕДОВАТЕЛЬНО ---------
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
res$mf_cur2 <- rbind(
    summ(cls$Dobrovolsky_Type_groups, "Dobrovolsky"), 
    summ(cls$FAO_Class_groups, "FAO"))
res$mf_cur2 <- res$mf_cur2[res$mf_cur2$n >= 2, ]

ggplot(res$mf_cur2, aes(n, mf, colour = classification)) +
    geom_vline(data = tmp$b, aes(xintercept = boundary, colour = classification),
               linetype = "dashed", alpha = 0.5, show.legend = FALSE) +
    geom_ribbon(aes(ymin = lower, ymax = upper, group = classification),
                fill = "grey60", alpha = 0.4, colour = NA) +
    geom_line() +
    labs(x = "Number of input parameters", y = "Multifunctionality") +
    theme_classic()
# Хорошо бы сохранять в pdf/svg для векторного качества
custom_save(pic$mf_cur2, "MF_sequential_random")

# D_mf-cur 3: УБЕРЕМ СКОРРЕЛИРОВАННЫЕ ПАРАМЕТРЫ -------------------
# повторим на новом наборе данных Вариант 1 и Вариант 2

## D0. Убираем из скоррелированных пар по одному параметру =====
vars_v3 <- clean_functional_vars
n_vars <- length(vars_v3)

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
## D1. Находим все пары с |r| >= 0.7 =====
tmp$strng_pairs <- cor_mat %>% 
    as.data.frame() %>% 
    rownames_to_column("id1") %>% 
    as_tibble() %>% 
    pivot_longer(names_to = "id2", values_to = "cor_val", -1) %>% 
    separate(id1, c("id1", "nm1"), "__") %>% 
    separate(id2, c("id2", "nm2"), "__") %>% 
    filter(id1 > 2, abs(cor_val) >= 0.7)

tmp$remove_vars <- tmp$strng_pairs %>% 
    select(nm1, nm2) %>% 
    flatten_chr() %>% 
    table %>% 
    sort %>% 
    `[`(. > 15) %>% # treshold 
    names()

# было: Из каждой сильной пары случайно исключаем один параметр (792 pairs)
# cat("Исходно параметров:", length(clean_functional_vars), "\n")
# cat("Сильных корреляционных пар:", nrow(strong_pairs), "\n")
# cat("Удалено параметров:", length(remove_vars), "\n")
# cat("Осталось параметров:", length(clean_functional_vars_v3), "\n")
# стало: убрали переменные, которые скоррелированы с 15+ другими 

## D2. Смотрим, что получилось и строим новую матрицу =====
# Оставляем в каждой группе только не удалённые параметры
# Переделал алгоритм удаления скореллированных и теперь другой результат, не пойму в чем дело
# clean_functional_vars_v3 <- setdiff(colnames(df_imputed), tmp$remove_vars)
dobr_v3 <- cls$Dobrovolsky_Type_groups %>% 
    map(~str_subset(.x, paste0(tmp$remove_vars, collapse = "|")), negate = T) %>% 
    # Убираем пустые группы, если такие возникли
    keep(~length(.x) > 0)
fao_v3  <- cls$FAO_Class_groups %>% 
    map(~str_subset(.x, paste0(tmp$remove_vars, collapse = "|")), negate = T) %>% 
    keep(~length(.x) > 0)

B_v3 <- sapply(select(df_imputed, -all_of(tmp$remove_vars)), function(x) {
    x <- as.numeric(x)
    x <- (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
    ave(x, biome, FUN = function(v) {
        v >= 0.5 * quantile(v, 0.95, na.rm = TRUE) # threshold порог = 50%
    })
})

# Доля участков, прошедших порог, для каждого параметра
tmp$p_v3 <- colMeans(B_v3, na.rm = TRUE)
## D3. Строим рисунки - Далее ничего не работает(( =====
# set.seed(1); R <- 1000
### D3.1. Без рандомизации #####

# Dobrovolsky
mf_dobr <- c()
done <- c()

for (g in dobr_v3) {
    for (m in seq_along(g)) {
        # browser()
        mf_dobr <- c(mf_dobr, mean(c(done, mean(tmp$p_v3[g[1:m]], na.rm = TRUE))))
    }; rm(m)
    done <- c(done, mean(tmp$p_v3[g], na.rm = TRUE))
}; rm(g)

# FAO
mf_fao <- c()
done <- c()

for (g in fao_v3) {
    for (m in seq_along(g)) {
        mf_fao <- c(mf_fao, mean(c(done, mean(p_v3[g[1:m]]))))
    }; rm(m)
    done <- c(done, mean(p_v3[g]))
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

### D3.2. С рандомизацией #####
# Dobrovolsky
random_dobr <- matrix(NA, nrow = length(mf_dobr), ncol = R)

for (r in 1:R) {
    
    groups_random <- lapply(dobr_v3, sample)
    mf <- c()
    done <- c()
    
    for (g in groups_random) {
        for (m in seq_along(g)) {
            mf <- c(mf, mean(c(done, mean(p_v3[g[1:m]]))))
        }; rm(m)
        done <- c(done, mean(p_v3[g]))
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
            mf <- c(mf, mean(c(done, mean(p_v3[g[1:m]]))))
        }; rm(m)
        done <- c(done, mean(p_v3[g]))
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

### D3.3. Новые границы групп #####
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

### D3.4. Рисунок без рандомизации #####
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

### D3.5. Рисунок с рандомизацией #####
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

# D_mf-cur 4: БЕЗ КЛАСТЕРОВ -------------------------------------------
## D1. Фактическая последовательность =========
# Порядок — тот, в котором параметры идут в clean_functional_vars_v3 / p_v3
tmp$sequential_curve <- tibble(
    n = seq_len(length(tmp$p_v3)),
    mf = cumsum(tmp$p_v3) / seq_len(length(tmp$p_v3))
)

## D2. Рандомизация параметров ============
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

## D3. Рисунок =======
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

# D_mf-cur 5: 1-20 параметров -------------------------
R <- 1000
max_n <- 20
# Ошибка: все 4 матрицы не рассчитываются верно, заполняются NA
## D5.1: Dobrovolsky: One cluster =======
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

## D5.2: Dobrovolsky: All clusters =======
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

## D5.3: FAO: One cluster ======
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

## D5.4: FAO: All clusters ======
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

## D5.5: таблица для рисунка =====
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

## D5.6: Рисунок: линии + дискретная ось X ====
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

# D_mf-cur 6: ВСЕ НЕ СКОРЕЛЛИРОВАННЫЕ ПАРАМЕТРЫ КАК 1-20 параметров ------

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
    }
}

#Все 4 на одном графике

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
# export ------------------------------------------------------------------
save.image("tmp.RData")
Sys.time() - time0


    