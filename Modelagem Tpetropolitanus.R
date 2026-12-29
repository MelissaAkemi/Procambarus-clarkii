library(ENMTML)
library(raster)
library(rJava)

# Dynamic path setup
dir_base <- "C:/Users/melia/Desktop/TCC"
dir_sp   <- file.path(dir_base, "Tpetropolitanus")

setwd(dir_sp)

# ================================================================
# IMPLEMENTAÇÃO DO MODELO DE NICHO ECOLÓGICO (ENMTML)
# ================================================================
ENMTML(
  # 1. Variáveis ambientais para treino (Área Nativa FEOW)
  pred_dir = file.path(dir_sp, "Variaveis_Nativas"),
  
  # 2. Tabela de ocorrências limpas (.txt)
  occ_file = file.path(dir_sp, "Occs/occs_nativa_Tpetropolitanus_selecionado.txt"),
  
  # 3. Área de projeção (Brasil - Histórico e Cenários Futuros)
  proj_dir = file.path(dir_sp, "Variaveis_Brasil"),
  
  # 4. Diretório de saída dos resultados
  result_dir = file.path(dir_sp, "Modelagem"),
  
  # 5. Parâmetros das ocorrências
  sp = "sp",
  x = "longitude",
  y = "latitude",
  min_occ = 5,
  thin_occ = NULL,
  
  # 6. Variáveis e acessibilidade
  colin_var = NULL, # VIF já executado previamente
  imp_var = TRUE,
  eval_occ = NULL,
  sp_accessible_area = NULL,
  
  # 7. Pseudoausências e particionamento
  pres_abs_ratio = 1,
  pseudoabs_method = c(method = 'RND'),
  part = c(method = 'BOOT', replicates = 10, proportion = 0.6),
  
  # 8. Salvamento e paralelação
  save_part = FALSE,
  save_final = TRUE,
  algorithm = c("MXS", "SVM", "RDF", "GAU"),
  cores = 1,
  
  # 9. Limiares, MSDM e Ensemble
  thr = c(type = 'SORENSEN'),
  msdm = c(method = 'PRES'),
  ensemble = c(method = "SUP", metric = "Sorensen"),
  extrapolation = FALSE
)
