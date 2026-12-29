library(terra)
library(humboldt)

setwd("C:/Users/melia/Desktop/TCC/Tdentatus")

# ==============================================================================
# 1. CONFIGURAÇÕES E CAMINHOS
# ==============================================================================
sp1_nome           <- "PClarkii"
sp2_nome           <- "Tdentatus"

arq_pclarkii       <- "C:/Users/melia/Desktop/TCC/PClarkii/occs/occs_nativa_Pclarkii_selecionado.txt"
arq_tdentatus      <- "C:/Users/melia/Desktop/TCC/Tdentatus/occs/occs_nativa_Tdentatus_selecionado.txt"

pasta_asc_pclarkii <- "C:/Users/melia/Desktop/TCC/PClarkii/Variaveis_Nativas"
pasta_asc_tdentatus<- "C:/Users/melia/Desktop/TCC/Tdentatus/Variaveis_Nativas"

n_iter             <- 1000  # Repetições para equivalência e background
R_grid             <- 100   # Resolução da grade do espaço ambiental
k_smooth           <- 2     # Parâmetro de suavização do kernel

# Criação da pasta para salvar gráficos
dir.create("Graficos", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# 2. LEITURA E FORMATAÇÃO DAS OCORRÊNCIAS (sp, x, y)
# ==============================================================================
ler_occs <- function(caminho) {
  primeira_linha <- readLines(caminho, n = 1, warn = FALSE)
  sep <- if (grepl("\t", primeira_linha)) "\t" else if (grepl(";", primeira_linha)) ";" else ","
  df <- read.table(caminho, header = TRUE, sep = sep, stringsAsFactors = FALSE)
  
  names(df) <- tolower(trimws(names(df)))
  col_x  <- intersect(c("x", "longitude", "lon", "long"), names(df))[1]
  col_y  <- intersect(c("y", "latitude", "lat"), names(df))[1]
  col_sp <- intersect(c("sp", "species", "especie"), names(df))[1]
  
  out <- data.frame(
    sp = if (!is.na(col_sp)) df[[col_sp]] else "sp",
    x  = as.numeric(df[[col_x]]),
    y  = as.numeric(df[[col_y]])
  )
  na.omit(out)
}

sp1 <- ler_occs(arq_pclarkii)
sp2 <- ler_occs(arq_tdentatus)

# ==============================================================================
# 3. LEITURA DOS RASTERS .asc DA ÁREA ACESSÍVEL (M) E LIMPEZA DE NODATA
# ==============================================================================
arqs_sp1 <- sort(list.files(pasta_asc_pclarkii, pattern = "\\.asc$", full.names = TRUE))
arqs_sp2 <- sort(list.files(pasta_asc_tdentatus, pattern = "\\.asc$", full.names = TRUE))
stopifnot(length(arqs_sp1) == length(arqs_sp2))

r_sp1 <- rast(arqs_sp1)
r_sp2 <- rast(arqs_sp2)
names(r_sp2) <- names(r_sp1)

# 1. NoData geral: corta negativos espúrios e positivos extremos
r_sp1[r_sp1 < -500 | r_sp1 > 1e6] <- NA
r_sp2[r_sp2 < -500 | r_sp2 > 1e6] <- NA

# 2. Correção cirúrgica para Q_hvi: elimina valores corrompidos de bilhões
for (nm in grep("hvi", names(r_sp1), ignore.case = TRUE, value = TRUE)) {
  r_sp1[[nm]][r_sp1[[nm]] > 100] <- NA
}
for (nm in grep("hvi", names(r_sp2), ignore.case = TRUE, value = TRUE)) {
  r_sp2[[nm]][r_sp2[[nm]] > 100] <- NA
}

# 3. Correção de segurança para vazão (Q_hm)
for (nm in grep("^Q_hm$", names(r_sp1), ignore.case = TRUE, value = TRUE)) {
  r_sp1[[nm]][r_sp1[[nm]] > 50000] <- NA
}
for (nm in grep("^Q_hm$", names(r_sp2), ignore.case = TRUE, value = TRUE)) {
  r_sp2[[nm]][r_sp2[[nm]] > 50000] <- NA
}

# Conversão para data.frame
env1 <- as.data.frame(r_sp1, xy = TRUE, na.rm = TRUE)
env2 <- as.data.frame(r_sp2, xy = TRUE, na.rm = TRUE)

# Colunas 1 e 2 são 'x' e 'y'; variáveis climáticas iniciam na coluna 3
e_var   <- 3:ncol(env1)
col_env <- e_var

# Remove linhas com valores não-finitos
env1 <- env1[is.finite(rowSums(env1[, e_var, drop = FALSE])), ]
env2 <- env2[is.finite(rowSums(env2[, e_var, drop = FALSE])), ]

# Filtra ocorrências garantindo valores válidos em todas as camadas
val_sp1 <- terra::extract(r_sp1, sp1[, c("x", "y")])
sp1 <- sp1[complete.cases(val_sp1), ]

val_sp2 <- terra::extract(r_sp2, sp2[, c("x", "y")])
sp2 <- sp2[complete.cases(val_sp2), ]

cat("Ocorrências válidas -> P. clarkii:", nrow(sp1), "| T. dentatus:", nrow(sp2), "\n")
cat("Variáveis ambientais consideradas:", length(e_var), "\n")

# ==============================================================================
# 4. ESPAÇO AMBIENTAL (PCA-env / HUMBOLDT G2E) — APENAS NOT (Brown & Carnaval 2019)
# ==============================================================================
# NOT: reduce.env = 0 e env.trim = FALSE (mantém o espaço climático total sem corte de NDT)
h <- humboldt.g2e(
  env1 = env1,
  env2 = env2,
  sp1  = sp1,
  sp2  = sp2,
  reduce.env = 0,
  reductype  = "PCA",
  non.analogous.environments = "YES",
  env.trim   = FALSE,
  e.var      = e_var,
  col.env    = col_env,
  rarefy.dist  = 0,
  rarefy.units = "km",
  env.reso   = res(r_sp1)[1],
  kern.smooth= k_smooth,
  R          = R_grid,
  run.silent = FALSE
)

scores.env12 <- rbind(h$scores.env1, h$scores.env2)
scores.env1  <- h$scores.env1
scores.env2  <- h$scores.env2
scores.sp1   <- h$scores.sp1
scores.sp2   <- h$scores.sp2

# ==============================================================================
# 5. DENSIDADES DE OCORRÊNCIA E HABITAT NO ESPAÇO AMBIENTAL (E-SPACE)
# ==============================================================================
cat("\nCalculando densidades no espaço ambiental...\n")

# Grades de densidade de ocorrência das espécies
z1 <- humboldt.grid.espace(
  glob.g      = scores.env12[1:2],
  glob.s      = scores.env1[1:2],
  sp          = scores.sp1[1:2],
  kern.smooth = k_smooth,
  R           = R_grid
)

z2 <- humboldt.grid.espace(
  glob.g      = scores.env12[1:2],
  glob.s      = scores.env2[1:2],
  sp          = scores.sp2[1:2],
  kern.smooth = k_smooth,
  R           = R_grid
)

# Grades de densidade ambiental (background de cada espécie para correção/diferença)
z_env1 <- humboldt.grid.espace(
  glob.g      = scores.env12[1:2],
  glob.s      = scores.env1[1:2],
  sp          = scores.env1[1:2],
  kern.smooth = k_smooth,
  R           = R_grid
)

z_env2 <- humboldt.grid.espace(
  glob.g      = scores.env12[1:2],
  glob.s      = scores.env2[1:2],
  sp          = scores.env2[1:2],
  kern.smooth = k_smooth,
  R           = R_grid
)

# ==============================================================================
# 6. TESTES ESTATÍSTICOS DE NICHO (NOT)
# ==============================================================================

# --- 6.1. Similaridade de Nicho (Schoener's D e Warren's I) ---
cat("\n[1/4] Calculando Sobreposição e Similaridade de Nicho...\n")
sim_not <- humboldt.niche.similarity(
  z1 = z1,
  z2 = z2,
  correct.env     = TRUE,
  nae             = "YES",
  thresh.espace.z = 0.001
)

# --- 6.2. Teste de Equivalência de Nicho ---
cat("\n[2/4] Executando Teste de Equivalência (", n_iter, "repetições)...\n")
eq_not <- humboldt.equivalence.stat(
  z1              = z1,
  z2              = z2,
  rep             = n_iter,
  correct.env     = TRUE,
  kern.smooth     = k_smooth,
  nae             = "YES",
  thresh.espace.z = 0.001,
  run.silent.equ  = FALSE,
  ncores          = 1
)

# --- 6.3. Testes de Background ---
cat("\n[3/4] Executando Teste de Background 1 -> 2 (", sp1_nome, "->", sp2_nome, ")...\n")
bg_1_2 <- humboldt.background.stat(
  g2e                = h,
  rep                = n_iter,
  sim.dir            = 1,
  env.reso           = res(r_sp1)[1],
  kern.smooth        = k_smooth,
  R                  = R_grid,
  correct.env        = TRUE,
  thresh.espace.z    = 0.001,
  force.equal.sample = FALSE,
  run.silent.bak     = FALSE,
  ncores             = 1
)

cat("\n[4/4] Executando Teste de Background 2 -> 1 (", sp2_nome, "->", sp1_nome, ")...\n")
bg_2_1 <- humboldt.background.stat(
  g2e                = h,
  rep                = n_iter,
  sim.dir            = 2,
  env.reso           = res(r_sp1)[1],
  kern.smooth        = k_smooth,
  R                  = R_grid,
  correct.env        = TRUE,
  thresh.espace.z    = 0.001,
  force.equal.sample = FALSE,
  run.silent.bak     = FALSE,
  ncores             = 1
)

# --- 6.4. Potential Niche Truncation Index (PNTI) ---
pnti_sp1 <- tryCatch({
  humboldt.pnt.index(scores.env12[1:2], scores.env1[1:2], scores.sp1[1:2], kern.smooth = k_smooth, R = R_grid)$pnt.index
}, error = function(e) NA)

pnti_sp2 <- tryCatch({
  humboldt.pnt.index(scores.env12[1:2], scores.env2[1:2], scores.sp2[1:2], kern.smooth = k_smooth, R = R_grid)$pnt.index
}, error = function(e) NA)

# ==============================================================================
# 7. GERAÇÃO E EXPORTAÇÃO DOS GRÁFICOS DO ESPAÇO AMBIENTAL (PNG 300 DPI)
# ==============================================================================
cat("\nGerando gráficos de alta resolução na pasta 'Graficos'...\n")

# 1. Gráficos de Densidade Individual (E-Space)
png("Graficos/PCA_Densidade_Nichos.png", width = 2400, height = 1200, res = 300)
par(mfrow = c(1, 2))

humboldt.plot.niche(
  z           = z1,
  title       = paste("Nicho Ambiental -", sp1_nome),
  name.axis1  = "PC1",
  name.axis2  = "PC2",
  correct.env = TRUE
)

humboldt.plot.niche(
  z           = z2,
  title       = paste("Nicho Ambiental -", sp2_nome),
  name.axis1  = "PC1",
  name.axis2  = "PC2",
  correct.env = TRUE
)
dev.off()

# 2. Gráfico de Comparação e Diferença de Nichos
diff_obj <- humboldt.espace.correction(
  Z.env1 = z_env1,
  Z.env2 = z_env2,
  Z.sp1  = z1,
  Z.sp2  = z2
)

png("Graficos/PCA_Diferenca_Nichos.png", width = 1800, height = 1800, res = 300)
humboldt.plot.espace.diff(
  espace.diff = diff_obj,
  correct.env = TRUE,
  type        = "species"
)
title(main = paste("Comparação de Nichos:", sp1_nome, "vs", sp2_nome))
dev.off()

# ==============================================================================
# 8. EXIBIÇÃO E EXPORTAÇÃO DOS RESULTADOS ESTATÍSTICOS (NOT)
# ==============================================================================
arquivo_resumo <- "Resultados_NOT_pclarkii_vs_tdentatus.txt"
sink(arquivo_resumo)

cat("================================================================\n")
cat("      NICHE OVERLAP TEST (NOT) - RESULTADOS ESTATÍSTICOS        \n")
cat("                  (Brown & Carnaval, 2019)                      \n")
cat("================================================================\n\n")

cat("Espécie 1:", sp1_nome, "- Ocorrências válidas:", nrow(sp1), "\n")
cat("Espécie 2:", sp2_nome, "- Ocorrências válidas:", nrow(sp2), "\n")
cat("Variáveis ambientais consideradas:", length(e_var), "\n\n")

cat("----------------------------------------------------------------\n")
cat("1. SIMILARIDADE DE NICHO (OBSERVADA)\n")
cat("----------------------------------------------------------------\n")
cat("Schoener's D :", round(sim_not$D, 5), "\n")
cat("Warren's I   :", round(sim_not$I, 5), "\n\n")

cat("----------------------------------------------------------------\n")
cat("2. TESTE DE EQUIVALÊNCIA DE NICHO\n")
cat("----------------------------------------------------------------\n")
cat("H0: Os nichos são equivalentes\n")
cat("D observado :", round(eq_not$obs$D, 5), "| p-valor (D):", round(eq_not$p.D, 5), "\n")
cat("I observado :", round(eq_not$obs$I, 5), "| p-valor (I):", round(eq_not$p.I, 5), "\n\n")

cat("----------------------------------------------------------------\n")
cat("3. TESTE DE BACKGROUND: ", sp1_nome, "->", sp2_nome, "\n")
cat("----------------------------------------------------------------\n")
cat("D observado :", round(bg_1_2$obs$D, 5), "| p-valor (D):", round(bg_1_2$p.D, 5), "\n")
cat("I observado :", round(bg_1_2$obs$I, 5), "| p-valor (I):", round(bg_1_2$p.I, 5), "\n\n")

cat("----------------------------------------------------------------\n")
cat("4. TESTE DE BACKGROUND: ", sp2_nome, "->", sp1_nome, "\n")
cat("----------------------------------------------------------------\n")
cat("D observado :", round(bg_2_1$obs$D, 5), "| p-valor (D):", round(bg_2_1$p.D, 5), "\n")
cat("I observado :", round(bg_2_1$obs$I, 5), "| p-valor (I):", round(bg_2_1$p.I, 5), "\n\n")

cat("----------------------------------------------------------------\n")
cat("5. POTENTIAL NICHE TRUNCATION INDEX (PNTI)\n")
cat("----------------------------------------------------------------\n")
cat("PNTI", sp1_nome, ":", round(pnti_sp1, 4), "\n")
cat("PNTI", sp2_nome, ":", round(pnti_sp2, 4), "\n")
cat("================================================================\n")

sink()

# Salva objetos em .rds para recarregar quando quiser
saveRDS(list(
  h        = h,
  z1       = z1,
  z2       = z2,
  diff_obj = diff_obj,
  sim      = sim_not,
  equiv    = eq_not,
  bg12     = bg_1_2,
  bg21     = bg_2_1
), file = "Objetos_Humboldt_NOT.rds")

# Exibe o conteúdo completo do resumo diretamente no console do R
cat("\n\n")
cat(readLines(arquivo_resumo), sep = "\n")
