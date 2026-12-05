export <- F
# initial -----------------------------------------------------------------
set.seed(1)
# backup_kse <- readRDS("tmp/backup_kse_2026-12-04.RDS")
# library(future.apply)
suppressPackageStartupMessages({
    library(mice)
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

# Обработка пропущенных данных --------------------------------------------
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

# Классификация и стандартизация ------------------------------------------
# Классификация 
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

# Стандартизация 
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
    x <- (x - min(x)) / (max(x) - min(x))
    ave(x, biome, FUN = function(v) v >= 0.5 * quantile(v, 0.95)) # threshold порог = 50%
})


# muclifunc_curves 1: БЕЗ РАНДОМИЗАЦИИ, от 2 ПАРАМ/ ПОСЛЕДОВАТЕЛЬНО --------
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
        }
        done <- cbind(done, rowMeans(B[, g, drop = FALSE]))
        n_before <- n_before + length(g)
    }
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

# muclifunc_curves 2: С РАНДОМИЗАЦИЕЙ, от 2 ПАРАМЕТРОВ ПОСЛЕДОВАТЕЛЬНО ---------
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

if(export){ # Хорошо бы сохранять в pdf/svg для векторного качества
    ggsave(paste0("export/MF_sequential_random_", Sys.Date(), ".png"), 
           pic$mf_cur2, width = 8, height = 5, dpi = 300)
} else {pic$mf_cur1}


muclifunc_curves 3: УБЕРЕМ СКОРРЕЛИРОВАННЫЕ ПАРАМЕТРЫ, повторим на новом наборе данных Вариант 1 и Вариант 2
muclifunc_curves 4: БЕЗ КЛАСТЕРОВ
muclifunc_curves 5: 1-20 параметров
muclifunc_curves 6: ВСЕ НЕ СКОРЕЛЛИРОВАННЫЕ ПАРАМЕТРЫ КАК 1-20 параметров
# export ------------------------------------------------------------------
save.image("tmp.RData")
Sys.time() - time0


    