# ================================================================
# COMPARACAO DE NICHO ECOLOGICO - CENARIO HISTORICO
#
# Procambarus clarkii x Tpetropolitanus
#
# 1. Selecao de variaveis ambientais comuns
# 2. Filtragem de ocorrencias
# 3. Amostragem de background
# 4. PCA-env / Humboldt G2E
# 5. Similaridade de nicho
# 6. Teste de equivalencia
# 7. Testes de background
# 8. Graficos do espaco ambiental (PCA-env)
#
# Compatibilidade:
# R 4.3.2
# raster 3.6.32
# humboldt 2.0.0.42926
#
# EXECUCAO EXCLUSIVA: HIST
# ================================================================

# ================================================================
# 0. PACOTES
# ================================================================
library(raster)
library(humboldt)

# ================================================================
# 1. CONFIGURACOES
# ================================================================
dir_base <- "C:/Users/melia/Desktop/TCC"
sp1_nome <- "PClarkii"
sp2_nome <- "Tpetropolitanus"

dir_nativo <- file.path(
  dir_base,
  sp1_nome,
  "Variaveis_Nativas"
)

dir_brasil_sp2 <- file.path(
  dir_base,
  sp2_nome,
  "Variaveis_Brasil"
)

# EXCLUSIVAMENTE CENARIO HISTORICO
cenario <- "hist"
dir_hist_sp2 <- file.path(
  dir_brasil_sp2,
  cenario
)

# Arquivos de ocorrencias
path_sp1 <- file.path(
  dir_base,
  sp1_nome,
  "Occs",
  paste0(
    "occs_nativa_",
    sp1_nome,
    "_selecionado.txt"
  )
)

path_sp2 <- file.path(
  dir_base,
  sp2_nome,
  "Occs",
  paste0(
    "occs_nativa_",
    sp2_nome,
    "_selecionado.txt"
  )
)

# Background
n_background <- 10000

# Repeticoes dos testes estatisticos
n_iter <- 1000

# Repeticoes do Humboldt G2E
R_humboldt <- 100

# Rarefacao espacial
rarefy_dist_km <- 10

set.seed(123)

# ================================================================
# 2. PASTAS DE SAIDA
# ================================================================
dir_saida <- file.path(
  dir_base,
  "Resultados_Invasao_Humboldt"
)

dir_resultados <- file.path(
  dir_saida,
  "Resultados_Humboldt"
)

dir_hist_saida <- file.path(
  dir_resultados,
  "Humboldt_hist"
)

dir.create(
  dir_hist_saida,
  recursive = TRUE,
  showWarnings = FALSE
)

# ================================================================
# 3. REGISTRAR VERSOES
# ================================================================
cat("========================================\n")
cat("VERSOES DOS PACOTES\n")
cat("========================================\n")
cat("R:", R.version.string, "\n")
cat("raster:", as.character(packageVersion("raster")), "\n")
cat("humboldt:", as.character(packageVersion("humboldt")), "\n")

# ================================================================
# 4. VALIDAR CAMINHOS
# ================================================================
if (!dir.exists(dir_nativo)) {
  stop("Pasta nativa inexistente: ", dir_nativo)
}

if (!dir.exists(dir_hist_sp2)) {
  stop("Pasta historica inexistente: ", dir_hist_sp2)
}

if (!file.exists(path_sp1)) {
  stop("Arquivo de ocorrencias PClarkii inexistente: ", path_sp1)
}

if (!file.exists(path_sp2)) {
  stop("Arquivo de ocorrencias Tpetropolitanus inexistente: ", path_sp2)
}

cat("\nArquivo de ocorrencias PClarkii:\n")
cat(path_sp1, "\n")

cat("\nArquivo de ocorrencias Tpetropolitanus:\n")
cat(path_sp2, "\n")

cat("\nAmbiente nativo PClarkii:\n")
cat(dir_nativo, "\n")

cat("\nAmbiente historico Tpetropolitanus:\n")
cat(dir_hist_sp2, "\n")

# ================================================================
# 5. FUNCOES AUXILIARES
# ================================================================
normalizar_nome <- function(x) {
  x <- tools::file_path_sans_ext(basename(x))
  x <- sub(
    "_(gfdl|hadgem|ipsl|miroc|mpiesm|wc2|hist|2p6|4p5|6p0|8p5).*$",
    "",
    x,
    ignore.case = TRUE
  )
  x <- gsub("[^[:alnum:]_]", "_", x)
  x
}

carregar_rasters <- function(pasta) {
  if (!dir.exists(pasta)) {
    stop("Pasta inexistente: ", pasta)
  }
  
  arquivos <- list.files(
    pasta,
    pattern = "\\.asc$",
    full.names = TRUE,
    ignore.case = TRUE
  )
  
  if (length(arquivos) == 0) {
    stop("Nenhum arquivo ASC encontrado em: ", pasta)
  }
  
  nomes <- vapply(
    arquivos,
    normalizar_nome,
    character(1)
  )
  
  if (anyDuplicated(nomes)) {
    duplicados <- unique(nomes[duplicated(nomes)])
    stop(
      "Nomes de variaveis duplicados em ", pasta, ":\n",
      paste(duplicados, collapse = ", ")
    )
  }
  
  cat("\nLendo rasters de:", pasta, "\n")
  
  r_list <- lapply(seq_along(arquivos), function(i) {
    nm <- nomes[i]
    cat("  ", basename(arquivos[i]), "->", nm, "\n")
    
    rst <- raster::raster(arquivos[i])
    
    # 1. NoData geral: remove valores absurdos negativos (< -500) e positivos (> 1.000.000)
    rst[rst < -500 | rst > 1e6] <- NA
    
    # 2. Correção específica para Q_hvi: índice hidrológico cujos valores reais ficam em 0-10
    # Corta o valor anômalo de 8.3 bilhões que estava destruindo os eixos da PCA
    if (grepl("hvi", nm, ignore.case = TRUE)) {
      rst[rst > 100] <- NA
    }
    
    # 3. Correção de segurança para vazões extremamente concentradas
    if (grepl("^q_hm$", nm, ignore.case = TRUE)) {
      rst[rst > 50000] <- NA
    }
    
    rst
  })
  
  r <- raster::stack(r_list)
  names(r) <- nomes
  
  if (raster::nlayers(r) != length(nomes)) {
    stop("Quantidade inesperada de camadas em: ", pasta)
  }
  
  alinhado <- raster::compareRaster(
    r,
    extent = TRUE,
    rowcol = TRUE,
    crs = TRUE,
    res = TRUE,
    orig = TRUE,
    rotation = TRUE,
    stopiffalse = FALSE,
    showwarning = FALSE
  )
  
  if (!isTRUE(alinhado)) {
    stop("Rasters desalinhados em: ", pasta)
  }
  
  r
}

alinhar_variaveis <- function(r, vars, descricao) {
  faltantes <- setdiff(vars, names(r))
  if (length(faltantes) > 0) {
    stop(
      "Variaveis ausentes em ", descricao, ":\n",
      paste(faltantes, collapse = ", ")
    )
  }
  r[[vars]]
}

ler_ocorrencias <- function(arquivo) {
  if (!file.exists(arquivo)) {
    stop("Arquivo inexistente: ", arquivo)
  }
  
  d <- read.delim(
    arquivo,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  nomes <- tolower(trimws(names(d)))
  ix_lon <- match("longitude", nomes)
  ix_lat <- match("latitude", nomes)
  
  if (is.na(ix_lon) || is.na(ix_lat)) {
    stop("O arquivo precisa conter longitude e latitude: ", arquivo)
  }
  
  d <- data.frame(
    x = suppressWarnings(as.numeric(d[[ix_lon]])),
    y = suppressWarnings(as.numeric(d[[ix_lat]]))
  )
  
  d <- d[
    complete.cases(d) & is.finite(d$x) & is.finite(d$y),
    ,
    drop = FALSE
  ]
  
  d <- d[!duplicated(d[, c("x", "y")]), , drop = FALSE]
  rownames(d) <- NULL
  
  if (nrow(d) == 0) {
    stop("Nenhuma ocorrencia valida em: ", arquivo)
  }
  
  d
}

pontos_na_extensao <- function(pontos, r) {
  ex <- raster::extent(r)
  pontos$x >= raster::xmin(ex) &
    pontos$x <= raster::xmax(ex) &
    pontos$y >= raster::ymin(ex) &
    pontos$y <= raster::ymax(ex)
}

filtrar_ocorrencias <- function(pontos, r, descricao, minimo = 5) {
  pontos <- pontos[pontos_na_extensao(pontos, r), , drop = FALSE]
  
  if (nrow(pontos) == 0) {
    stop("Nenhuma ocorrencia dentro da extensao: ", descricao)
  }
  
  valores <- raster::extract(r, pontos[, c("x", "y"), drop = FALSE])
  valores <- as.matrix(valores)
  
  ok <- complete.cases(valores) & apply(valores, 1, function(z) all(is.finite(z)))
  pontos <- pontos[ok, , drop = FALSE]
  pontos <- pontos[!duplicated(pontos[, c("x", "y")]), , drop = FALSE]
  
  if (nrow(pontos) < minimo) {
    stop(
      "Apenas ", nrow(pontos),
      " ocorrencias validas em ", descricao,
      ". Minimo exigido: ", minimo
    )
  }
  
  rownames(pontos) <- NULL
  pontos
}

amostrar_background <- function(r, n, vars, incluir_xy = TRUE) {
  amostra <- raster::sampleRandom(
    r,
    size = n,
    na.rm = TRUE,
    xy = incluir_xy
  )
  
  amostra <- as.data.frame(amostra)
  
  if (nrow(amostra) == 0) {
    stop("Background sem linhas.")
  }
  
  n_esperado <- length(vars) + if (incluir_xy) 2L else 0L
  
  if (ncol(amostra) != n_esperado) {
    stop(
      "Numero inesperado de colunas no background.\n",
      "Esperado: ", n_esperado, "\nRecebido: ", ncol(amostra)
    )
  }
  
  if (incluir_xy) {
    names(amostra) <- c("x", "y", vars)
  } else {
    names(amostra) <- vars
  }
  
  cols_env <- if (incluir_xy) vars else names(amostra)
  mat <- as.matrix(amostra[, cols_env, drop = FALSE])
  
  ok <- complete.cases(mat) & apply(mat, 1, function(z) all(is.finite(z)))
  amostra <- amostra[ok, , drop = FALSE]
  
  if (nrow(amostra) == 0) {
    stop("Background sem valores ambientais validos.")
  }
  
  rownames(amostra) <- NULL
  amostra
}

variancia_valida <- function(x) {
  x <- x[is.finite(x)]
  if (length(unique(x)) < 2) return(FALSE)
  v <- stats::var(x)
  is.finite(v) && v > 0
}

extrair_valores_ocorrencias <- function(r, pontos) {
  valores <- as.data.frame(
    raster::extract(r, pontos[, c("x", "y"), drop = FALSE])
  )
  names(valores) <- names(r)
  valores
}

# ================================================================
# 6. CARREGAR OCORRENCIAS
# ================================================================
cat("\n========================================\n")
cat("CARREGANDO OCORRENCIAS\n")
cat("========================================\n")
occ1 <- ler_ocorrencias(path_sp1)
occ2 <- ler_ocorrencias(path_sp2)

cat("\nOcorrencias inicialmente disponiveis:\n")
cat(sp1_nome, ": ", nrow(occ1), "\n", sep = "")
cat(sp2_nome, ": ", nrow(occ2), "\n", sep = "")

# ================================================================
# 7. CARREGAR AMBIENTES
# ================================================================
cat("\n========================================\n")
cat("CARREGANDO AMBIENTES\n")
cat("========================================\n")
env_nativo <- carregar_rasters(dir_nativo)
env_hist_sp2 <- carregar_rasters(dir_hist_sp2)

cat("\nVariaveis nativas de PClarkii:\n")
print(names(env_nativo))

cat("\nVariaveis historicas de Tpetropolitanus:\n")
print(names(env_hist_sp2))

# ================================================================
# 8. DEFINIR VARIAVEIS COMUNS
# ================================================================
vars_comuns <- intersect(
  names(env_nativo),
  names(env_hist_sp2)
)

cat("\nVariaveis presentes nos dois ambientes:\n")
print(vars_comuns)

if (length(vars_comuns) < 2) {
  stop("Menos de duas variaveis ambientais comuns.")
}

env1 <- alinhar_variaveis(env_nativo, vars_comuns, "PClarkii nativo")
env2 <- alinhar_variaveis(env_hist_sp2, vars_comuns, "Tpetropolitanus historico")

# ================================================================
# 9. FILTRAR OCORRENCIAS
# ================================================================
cat("\n========================================\n")
cat("FILTRANDO OCORRENCIAS\n")
cat("========================================\n")
occ1_ok <- filtrar_ocorrencias(occ1, env1, "PClarkii nativo", minimo = 5)
occ2_ok <- filtrar_ocorrencias(occ2, env2, "Tpetropolitanus historico", minimo = 5)

val1 <- extrair_valores_ocorrencias(env1, occ1_ok)
val2 <- extrair_valores_ocorrencias(env2, occ2_ok)

cat("\nOcorrencias validas:\n")
cat("PClarkii:", nrow(occ1_ok), "\n")
cat("Tpetropolitanus:", nrow(occ2_ok), "\n")

# ================================================================
# 10. REMOVER VARIAVEIS SEM VARIANCIA
# ================================================================
vars_validas <- vars_comuns[
  vapply(
    vars_comuns,
    function(v) {
      variancia_valida(val1[[v]]) && variancia_valida(val2[[v]])
    },
    logical(1)
  )
]

vars_invalidas <- setdiff(vars_comuns, vars_validas)

cat("\nVariaveis mantidas:\n")
print(vars_validas)

cat("\nVariaveis removidas por falta de variancia:\n")
print(vars_invalidas)

if (length(vars_validas) < 2) {
  stop("Menos de duas variaveis validas para Humboldt.")
}

env1 <- env1[[vars_validas]]
env2 <- env2[[vars_validas]]
val1 <- val1[, vars_validas, drop = FALSE]
val2 <- val2[, vars_validas, drop = FALSE]

# ================================================================
# 11. BACKGROUND AMBIENTAL
# ================================================================
cat("\n========================================\n")
cat("AMOSTRANDO BACKGROUND\n")
cat("========================================\n")
bg1 <- amostrar_background(env1, n_background, vars_validas, incluir_xy = TRUE)
bg2 <- amostrar_background(env2, n_background, vars_validas, incluir_xy = TRUE)

cat("\nBackground PClarkii:", nrow(bg1), "\n")
cat("Background Tpetropolitanus:", nrow(bg2), "\n")

# ================================================================
# 12. FORMATAR OCORRENCIAS PARA HUMBOLDT
# ================================================================
sp1_h <- data.frame(
  sp = rep(sp1_nome, nrow(occ1_ok)),
  x = occ1_ok$x,
  y = occ1_ok$y
)

sp2_h <- data.frame(
  sp = rep(sp2_nome, nrow(occ2_ok)),
  x = occ2_ok$x,
  y = occ2_ok$y
)

# Colunas 1 e 2 sao coordenadas (x, y)
# As variaveis ambientais comecam na coluna 3
e_var <- seq.int(3L, 2L + length(vars_validas))

cat("\nColunas ambientais do background:\n")
print(e_var)

cat("\nVariaveis ambientais:\n")
print(vars_validas)

# ================================================================
# 13. RESOLUCAO AMBIENTAL
# ================================================================
env_reso_h <- as.numeric(raster::res(env1)[1])
cat("\nResolucao ambiental utilizada:", env_reso_h, "\n")

# ================================================================
# 14. HUMBOLDT G2E / PCA-ENV
# ================================================================
cat("\n========================================\n")
cat("EXECUTANDO HUMBOLDT G2E\n")
cat("========================================\n")
h <- humboldt::humboldt.g2e(
  env1 = bg1,
  env2 = bg2,
  sp1 = sp1_h,
  sp2 = sp2_h,
  reduce.env = 2,
  reductype = "PCA",
  non.analogous.environments = "NO",
  env.trim = FALSE,
  e.var = e_var,
  col.env = e_var,
  env.reso = env_reso_h,
  rarefy.dist = rarefy_dist_km,
  R = R_humboldt,
  run.silent = FALSE
)

# ================================================================
# 15. VALIDAR SAIDAS
# ================================================================
campos_obrigatorios <- c(
  "scores.env1",
  "scores.env2",
  "scores.sp1",
  "scores.sp2",
  "R",
  "kern.smooth"
)

campos_faltantes <- setdiff(campos_obrigatorios, names(h))
if (length(campos_faltantes) > 0) {
  stop("Campos ausentes na saida Humboldt:\n", paste(campos_faltantes, collapse = ", "))
}

conferir_eixos <- function(obj, nome_obj) {
  if (is.null(dim(obj))) stop("Objeto sem estrutura tabular: ", nome_obj)
  if (!all(c("Axis1", "Axis2") %in% colnames(obj))) {
    stop(
      "Axis1/Axis2 ausentes em ", nome_obj,
      ". Colunas encontradas: ", paste(colnames(obj), collapse = ", ")
    )
  }
  obj[, c("Axis1", "Axis2"), drop = FALSE]
}

scores.env1 <- conferir_eixos(h$scores.env1, "scores.env1")
scores.env2 <- conferir_eixos(h$scores.env2, "scores.env2")
scores.sp1 <- conferir_eixos(h$scores.sp1, "scores.sp1")
scores.sp2 <- conferir_eixos(h$scores.sp2, "scores.sp2")
scores.env12 <- rbind(scores.env1, scores.env2)

# ================================================================
# 16. DENSIDADES NO ESPACO AMBIENTAL
# ================================================================
cat("\n========================================\n")
cat("CALCULANDO DENSIDADES PCA-ENV\n")
cat("========================================\n")

# 16.1. Densidades de ocorrencia das especies (sp)
z1 <- humboldt::humboldt.grid.espace(
  glob.g = scores.env12,
  glob.s = scores.env1,
  sp = scores.sp1,
  R = h$R,
  kern.smooth = h$kern.smooth
)

z2 <- humboldt::humboldt.grid.espace(
  glob.g = scores.env12,
  glob.s = scores.env2,
  sp = scores.sp2,
  R = h$R,
  kern.smooth = h$kern.smooth
)

# 16.2. Densidades do espaco ambiental disponivel (background)
# Essenciais para alimentar o Z.env1 e Z.env2 na correcao de sobreposicao
z.env1 <- humboldt::humboldt.grid.espace(
  glob.g = scores.env12,
  glob.s = scores.env1,
  sp = scores.env1,
  R = h$R,
  kern.smooth = h$kern.smooth
)

z.env2 <- humboldt::humboldt.grid.espace(
  glob.g = scores.env12,
  glob.s = scores.env2,
  sp = scores.env2,
  R = h$R,
  kern.smooth = h$kern.smooth
)

# ================================================================
# 17. SIMILARIDADE DE NICHO
# ================================================================
cat("\n========================================\n")
cat("SIMILARIDADE DE NICHO\n")
cat("========================================\n")
sobreposicao <- humboldt::humboldt.niche.similarity(
  z1 = z1,
  z2 = z2,
  correct.env = TRUE,
  nae = "NO",
  thresh.espace.z = 0.001
)
print(sobreposicao)

# ================================================================
# 18. TESTE DE EQUIVALENCIA
# ================================================================
cat("\n========================================\n")
cat("TESTE DE EQUIVALENCIA\n")
cat("========================================\n")
teste_equivalencia <- humboldt::humboldt.equivalence.stat(
  z1 = z1,
  z2 = z2,
  rep = n_iter,
  correct.env = TRUE,
  kern.smooth = h$kern.smooth,
  nae = "NO",
  thresh.espace.z = 0.001,
  run.silent.equ = FALSE,
  ncores = 1
)
print(teste_equivalencia)

# ================================================================
# 19. TESTE DE BACKGROUND - DIRECAO 1
# ================================================================
cat("\n========================================\n")
cat("TESTE DE BACKGROUND 1 -> 2\n")
cat("========================================\n")
teste_background_1 <- humboldt::humboldt.background.stat(
  g2e = h,
  rep = n_iter,
  sim.dir = 1,
  env.reso = env_reso_h,
  kern.smooth = h$kern.smooth,
  R = h$R,
  correct.env = TRUE,
  thresh.espace.z = 0.001,
  force.equal.sample = FALSE,
  run.silent.bak = FALSE,
  ncores = 1
)
print(teste_background_1)

# ================================================================
# 20. TESTE DE BACKGROUND - DIRECAO 2
# ================================================================
cat("\n========================================\n")
cat("TESTE DE BACKGROUND 2 -> 1\n")
cat("========================================\n")
teste_background_2 <- humboldt::humboldt.background.stat(
  g2e = h,
  rep = n_iter,
  sim.dir = 2,
  env.reso = env_reso_h,
  kern.smooth = h$kern.smooth,
  R = h$R,
  correct.env = TRUE,
  thresh.espace.z = 0.001,
  force.equal.sample = FALSE,
  run.silent.bak = FALSE,
  ncores = 1
)
print(teste_background_2)

# ================================================================
# 20.5. GERAR E SALVAR GRAFICOS DO NICHO (PCA-ENV)
# ================================================================
cat("\n========================================\n")
cat("GERANDO GRAFICOS DO ESPACO AMBIENTAL\n")
cat("========================================\n")

dir_graficos <- file.path(dir_hist_saida, "Graficos")
dir.create(dir_graficos, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------
# 1. Graficos de Densidade Individual (E-Space)
# ------------------------------------------------
arquivo_espace <- file.path(dir_graficos, "PCA_Densidade_Nichos.png")
png(arquivo_espace, width = 2400, height = 1200, res = 300)
par(mfrow = c(1, 2))

# Nicho da Especie 1 corrigido pela disponibilidade ambiental
humboldt::humboldt.plot.niche(
  z1,
  title = paste("Nicho Ambiental -", sp1_nome),
  name.axis1 = "PC1",
  name.axis2 = "PC2",
  correct.env = TRUE
)

# Nicho da Especie 2 corrigido pela disponibilidade ambiental
humboldt::humboldt.plot.niche(
  z2,
  title = paste("Nicho Ambiental -", sp2_nome),
  name.axis1 = "PC1",
  name.axis2 = "PC2",
  correct.env = TRUE
)
dev.off()

# ------------------------------------------------
# 2. Grafico de Comparacao e Diferenca de Nichos
# ------------------------------------------------
arquivo_diff <- file.path(dir_graficos, "PCA_Diferenca_Nichos.png")
png(arquivo_diff, width = 1800, height = 1800, res = 300)

# Passa corretamente Z.env (ambiente) e Z.sp (especies)
diff_obj <- humboldt::humboldt.espace.correction(
  Z.env1 = z.env1,
  Z.env2 = z.env2,
  Z.sp1 = z1,
  Z.sp2 = z2
)

# A propria funcao humboldt.plot.espace.diff já insere o titulo e a legenda oficial
humboldt::humboldt.plot.espace.diff(
  diff_obj,
  correct.env = TRUE,
  type = "species"
)
dev.off()

cat("Graficos salvos com sucesso na pasta 'Graficos'.\n")


# ------------------------------------------------
# 2. Grafico de Comparacao e Diferenca de Nichos
# ------------------------------------------------
arquivo_diff <- file.path(dir_graficos, "PCA_Diferenca_Nichos.png")
png(arquivo_diff, width = 1800, height = 1800, res = 300)

diff_obj <- humboldt::humboldt.espace.correction(
  Z.env1 = z1,
  Z.env2 = z2,
  Z.sp1 = z1,
  Z.sp2 = z2
)

humboldt::humboldt.plot.espace.diff(
  diff_obj,
  correct.env = TRUE,
  type = "species"
)
title(main = paste("Comparacao de Nichos:", sp1_nome, "vs", sp2_nome))
dev.off()

cat("Graficos salvos com sucesso na pasta 'Graficos'.\n")

# ================================================================
# 21. SALVAR RESULTADOS
# ================================================================
cat("\n========================================\n")
cat("SALVANDO RESULTADOS\n")
cat("========================================\n")

# 21.1. Objeto Humboldt
saveRDS(h, file.path(dir_hist_saida, "Objeto_Humboldt_hist.rds"))

# 21.2. Objetos PCA-env
saveRDS(
  list(
    scores_env1 = scores.env1,
    scores_env2 = scores.env2,
    scores_sp1 = scores.sp1,
    scores_sp2 = scores.sp2,
    scores_env12 = scores.env12,
    z1 = z1,
    z2 = z2
  ),
  file.path(dir_hist_saida, "Espace_hist.rds")
)

# 21.3. Resumo dos resultados
resultados_hist <- list(
  cenario = cenario,
  especie_1 = sp1_nome,
  especie_2 = sp2_nome,
  n_ocorrencias_sp1 = nrow(sp1_h),
  n_ocorrencias_sp2 = nrow(sp2_h),
  variaveis = vars_validas,
  variaveis_removidas = vars_invalidas,
  background_sp1 = nrow(bg1),
  background_sp2 = nrow(bg2),
  resolucao = env_reso_h,
  rarefy_dist_km = rarefy_dist_km,
  R_humboldt = R_humboldt,
  n_iter = n_iter,
  sobreposicao = sobreposicao,
  equivalencia = teste_equivalencia,
  background_1 = teste_background_1,
  background_2 = teste_background_2
)
saveRDS(resultados_hist, file.path(dir_hist_saida, "Resumo_Resultados_Humboldt_hist.rds"))

# 21.4. Resumo em TXT
arquivo_txt <- file.path(dir_hist_saida, "Resultados_hist.txt")
linhas <- capture.output({
  cat("========================================\n")
  cat("HUMBOLDT - CENARIO HISTORICO\n")
  cat("========================================\n\n")
  cat("Especie 1:", sp1_nome, "\n")
  cat("Especie 2:", sp2_nome, "\n\n")
  cat("Ocorrencias validas:\n")
  cat(sp1_nome, ":", nrow(sp1_h), "\n")
  cat(sp2_nome, ":", nrow(sp2_h), "\n\n")
  cat("Variaveis ambientais utilizadas:\n")
  print(vars_validas)
  cat("\nVariaveis removidas:\n")
  print(vars_invalidas)
  cat("\nResolucao ambiental:\n")
  print(env_reso_h)
  cat("\nDistancia de rarefacao:\n")
  print(rarefy_dist_km)
  cat("\n========================================\n")
  cat("SIMILARIDADE DE NICHO\n")
  cat("========================================\n")
  print(sobreposicao)
  cat("\n========================================\n")
  cat("TESTE DE EQUIVALENCIA\n")
  cat("========================================\n")
  print(teste_equivalencia)
  cat("\n========================================\n")
  cat("BACKGROUND 1 -> 2\n")
  cat("========================================\n")
  print(teste_background_1)
  cat("\n========================================\n")
  cat("BACKGROUND 2 -> 1\n")
  cat("========================================\n")
  print(teste_background_2)
})
writeLines(linhas, arquivo_txt)

# 21.5. Variaveis utilizadas
write.csv(
  data.frame(Variavel = vars_validas),
  file.path(dir_hist_saida, "Variaveis_Humboldt_hist.csv"),
  row.names = FALSE
)

# 21.6. Ocorrencias utilizadas
write.csv(
  occ1_ok,
  file.path(dir_hist_saida, "Ocorrencias_PClarkii_hist.csv"),
  row.names = FALSE
)
write.csv(
  occ2_ok,
  file.path(dir_hist_saida, "Ocorrencias_Tpetropolitanus_hist.csv"),
  row.names = FALSE
)

# ================================================================
# 22. FINALIZACAO
# ================================================================
cat("\n========================================\n")
cat("ANALISE HISTORICA FINALIZADA\n")
cat("========================================\n")
cat("\nOcorrencias utilizadas:\n")
cat(sp1_nome, ": ", nrow(sp1_h), "\n", sep = "")
cat(sp2_nome, ": ", nrow(sp2_h), "\n", sep = "")
cat("\nVariaveis utilizadas:\n")
print(vars_validas)
cat("\nResultados salvos em:\n")
cat(dir_hist_saida, "\n")
cat("\nArquivos gerados:\n")
cat("- Objeto_Humboldt_hist.rds\n")
cat("- Espace_hist.rds\n")
cat("- Resumo_Resultados_Humboldt_hist.rds\n")
cat("- Resultados_hist.txt\n")
cat("- Variaveis_Humboldt_hist.csv\n")
cat("- Ocorrencias_PClarkii_hist.csv\n")
cat("- Ocorrencias_Tpetropolitanus_hist.csv\n")
cat("- Graficos/PCA_Densidade_Nichos.png\n")
cat("- Graficos/PCA_Diferenca_Nichos.png\n")
cat("\n========================================\n")
cat("FIM\n")
cat("========================================\n")
