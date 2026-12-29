##################################################################
# WORKFLOW COMPLETO E INTEGRADO: Trichodactylus petropolitanus
# Estrutura de Pastas e Modelagem de Nicho Ecológico (TCC)
##################################################################

# ================================================================
# 1. SETUP DE PACOTES E CRIAÇÃO DE DIRETÓRIOS DE TRABALHO
# ================================================================
library(sf)
library(terra) # Pacote 'terra' para alta performance em dados raster
library(dplyr)
library(rgbif)
library(leaflet)
library(mapedit)
library(htmlwidgets)
library(leaflet.providers)

# Diretório base do projeto
dir_base <- "C:/Users/melia/Desktop/TCC"
dir_sp   <- file.path(dir_base, "Tpetropolitanus")
setwd(dir_sp)

# Criar pastas para organização das variáveis e saídas do modelo
pasta_nativas <- file.path(dir_sp, "Variaveis_Nativas")
pasta_brasil  <- file.path(dir_sp, "Variaveis_Brasil")
pasta_modelos <- file.path(dir_sp, "Modelagem")

dir.create(pasta_nativas, showWarnings = FALSE, recursive = TRUE)
dir.create(pasta_brasil,  showWarnings = FALSE, recursive = TRUE)
dir.create(pasta_modelos, showWarnings = FALSE, recursive = TRUE)


# ================================================================
# 2. GBIF: DOWNLOAD, IMPORTAÇÃO E METADADOS
# ================================================================
sp <- "Trichodactylus petropolitanus"

# Obter a chave taxonômica do GBIF
occ_search_data <- occ_search(scientificName = sp)$data
taxon_key       <- unique(occ_search_data$taxonKey)[1]

# Solicitar o download no GBIF
gbif_download <- occ_download(pred("taxonKey", taxon_key), format = "SIMPLE_CSV")

# Gerar arquivo de metadados e aguardar conclusão do download
sink("metadata.txt")
occ_download_wait(gbif_download)
sink()

# Importar o arquivo zip baixado do GBIF
data <- occ_download_get(gbif_download) %>%
  occ_download_import()

# Estruturar o dataframe inicial de ocorrências
occ_gbif <- data.frame(
  sp        = data$species,
  longitude = data$decimalLongitude,
  latitude  = data$decimalLatitude,
  occID     = data$gbifID,
  datasetID = data$datasetKey,
  year      = data$year,
  prov      = "gbif",
  stringsAsFactors = FALSE
)

# Filtrar apenas registros com coordenadas completas
occ_gbif <- occ_gbif[complete.cases(occ_gbif[, c("longitude", "latitude")]), ]

# Salvar o arquivo GBIF original limpo
arq_gbif_raw <- paste0("gbif_", gsub(" ", "_", sp), ".csv")
write.csv(occ_gbif, arq_gbif_raw, row.names = FALSE)


# ================================================================
# 3. LIMPEZA MANUAL INTERATIVA E REMOÇÃO DE ERROS
# ================================================================
occ <- read.csv(arq_gbif_raw, stringsAsFactors = FALSE)
occ$id_point <- seq_len(nrow(occ))

# Converter para objeto espacial SF
occ_sf <- st_as_sf(occ, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)

# Criar rótulos para exibição no mapa interativo
occ_sf$label_text <- paste0(
  "<b>ID:</b> ", occ_sf$id_point,
  "<br><b>Espécie:</b> ", occ_sf$sp,
  "<br><b>Fonte:</b> ", occ_sf$prov
)

# Mapa interativo Leaflet para seleção visual
m_edit <- leaflet(occ_sf) %>%
  addTiles() %>%
  addCircleMarkers(
    lng = ~longitude, lat = ~latitude,
    radius = 4, stroke = TRUE, weight = 1, fillOpacity = 0.8,
    popup = ~label_text
  )

# Seleção interativa com trava para sessões não-interativas
if (interactive()) {
  selected_points <- selectFeatures(occ_sf, map = m_edit)
  if (!is.null(selected_points) && nrow(selected_points) > 0) {
    message(nrow(selected_points), " ponto(s) selecionado(s) para exclusão.")
    occ_clean <- occ %>% filter(!id_point %in% selected_points$id_point)
  } else {
    message("Nenhum ponto foi selecionado para exclusão manual.")
    occ_clean <- occ
  }
} else {
  message("Sessão não-interativa. Etapa de seleção manual ignorada.")
  occ_clean <- occ
}

# Salvar primeiro resultado da limpeza interativa
write.csv(occ_clean, "occs_cleaned.csv", row.names = FALSE)

# Remover coordenadas nulas/inválidas (0,0)
occ_clean <- occ_clean %>% filter(longitude != 0, latitude != 0)
occ_sf_clean <- st_as_sf(occ_clean, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)

# Salvar dataset final de coordenadas limpas
write.csv(st_drop_geometry(occ_sf_clean), "occslimpas_Tpetropolitanus.csv", row.names = FALSE)


# ================================================================
# 4. FILTRAGEM GEOGRÁFICA POR BOUNDING BOX (AMÉRICA DO SUL)
# ================================================================
occ_nativa_box <- occ_clean %>%
  filter(
    longitude >= -75 & longitude <= -34,
    latitude  >= -35 & latitude  <=  10
  )

message("Total de pontos nativos selecionados por caixa delimitadora (América do Sul): ", nrow(occ_nativa_box))
write.csv(occ_nativa_box, "occs_nativa_Tpetropolitanus.csv", row.names = FALSE)


# ================================================================
# 5. FILTRAGEM ESPACIAL VIA ECORREGIÕES NATIVAS FEOW
# ================================================================
caminho_feow <- file.path(dir_base, "FEOW/feow_hydrosheds.shp")
feow_global  <- read_sf(caminho_feow) %>% st_make_valid()

if (is.na(st_crs(feow_global))) {
  st_crs(feow_global) <- 4326
}

# Garantir mesmo CRS entre os pontos e o shapefile
occ_sf_clean <- st_transform(occ_sf_clean, st_crs(feow_global))

# Identificação dinâmica das ecorregiões FEOW nativas onde os pontos incidem
feow_com_ocorrencias <- st_join(occ_sf_clean, feow_global)

# Obter vetor com os IDs das ecorregiões nativas
ids_nativos <- unique(feow_com_ocorrencias$FEOW_ID)
ids_nativos <- ids_nativos[!is.na(ids_nativos)]

# Filtrar e unir as ecorregiões nativas em um único polígono
feow_nativas_sf  <- feow_global %>% filter(FEOW_ID %in% ids_nativos)
area_nativa_feow <- st_union(feow_nativas_sf) %>% st_as_sf()
st_crs(area_nativa_feow) <- 4326

# Exportar shapefile da área nativa
write_sf(area_nativa_feow, "area_nativa_Tpetropolitanus_FEOW.shp")

# Interseção espacial: manter apenas pontos que caem na área nativa FEOW
occ_nativas_feow <- st_intersection(occ_sf_clean, area_nativa_feow)

message("Total de pontos mantidos na área nativa FEOW: ", nrow(occ_nativas_feow))
write.csv(st_drop_geometry(occ_nativas_feow), "occs_FEOW_nativas_Tpetropolitanus.csv", row.names = FALSE)

# Formatando saída para ENMTML (.txt delimitado por tabulação)
coords_nativas <- st_coordinates(occ_nativas_feow)
occs_enmtml <- data.frame(
  sp        = "Trichodactylus_petropolitanus",
  longitude = coords_nativas[, "X"],
  latitude  = coords_nativas[, "Y"]
) %>% distinct()

write.table(
  occs_enmtml,
  file      = "occs_nativa_Tpetropolitanus_selecionado.txt",
  sep       = "\t",
  row.names = FALSE,
  quote     = FALSE
)


# ================================================================
# 6. GERAÇÃO DE MAPAS, PDFS E VISUALIZAÇÕES HTML
# ================================================================
caminho_mundo <- file.path(dir_base, "Mundo/ne_10m_admin_0_countries.shp")
world <- read_sf(caminho_mundo)

pdf("occs_Tpetropolitanus.pdf")
plot(st_geometry(world), border = "grey60", axes = TRUE)
plot(st_geometry(occ_sf_clean), add = TRUE, col = "black", pch = 16, cex = 0.5)
dev.off()

pdf("mapa.pdf")
plot(st_geometry(world), border = "grey60", col = "gray90", axes = TRUE)
plot(st_geometry(occ_sf_clean), add = TRUE, col = "darkgreen", pch = 19, cex = 0.2)
dev.off()

m_final <- leaflet(occ_sf_clean) %>%
  addProviderTiles(providers$CartoDB.Positron) %>%
  addCircleMarkers(
    lng = ~longitude, lat = ~latitude,
    radius = 4, stroke = TRUE, weight = 1, fillOpacity = 0.8
  )

saveWidget(m_final, "mapa_ocorrencias_T.petropolitanus.html", selfcontained = TRUE)


# ==============================================================================
# 7. PROCESSAMENTO AUTOMATIZADO DE VARIÁVEIS - HISTÓRICO E FUTUROS (PACOTE TERRA)
# ==============================================================================
pasta_base_vif <- file.path(dir_base, "variaveis")
cenarios <- c("hist", "2p6", "4p5", "6p0", "8p5")

# Polígono do Brasil para corte da área de projeção
brasil_shp <- world %>% filter(ADMIN == "Brazil")

# Carregamento seguro da área nativa caso a Seção 7 seja executada separadamente
if (!exists("area_nativa_feow")) {
  area_nativa_feow <- read_sf("area_nativa_Tpetropolitanus_FEOW.shp")
}

for (cenario in cenarios) {
  
  cat("\n========================================\n")
  cat("Processando cenário:", cenario, "(T. petropolitanus)\n")
  cat("========================================\n")
  
  pasta_cenario <- file.path(pasta_base_vif, cenario)
  arquivos_nc   <- list.files(pasta_cenario, pattern = "\\.nc$", full.names = TRUE)
  
  if (length(arquivos_nc) == 0) {
    warning("Nenhum arquivo .nc encontrado na pasta: ", pasta_cenario)
    next
  }
  
  # Ordena arquivos para garantir sincronia
  arquivos_nc <- sort(arquivos_nc)
  
  # 1. Extração dinâmica dos nomes das variáveis a partir dos arquivos
  nomes_vars <- basename(arquivos_nc) %>%
    gsub("_gfdl_.*", "", .) %>%   # Remove sufixos do modelo/período
    gsub("-", "_", .)             # Padroniza hífens para underline
  
  # 2. Carregamento com o pacote terra
  predictors <- rast(arquivos_nc)
  
  # 3. Atribuição dos nomes corretos às camadas do raster
  names(predictors) <- nomes_vars
  
  # ----------------------------------------------------------------------------
  # A) CORTAR E MASCARAR PARA O BRASIL (Área de Projeção - Todos os cenários)
  # ----------------------------------------------------------------------------
  pasta_saida_brasil_cenario <- file.path(pasta_brasil, cenario)
  dir.create(pasta_saida_brasil_cenario, recursive = TRUE, showWarnings = FALSE)
  
  predictors_brasil <- crop(predictors, vect(brasil_shp))
  predictors_brasil <- mask(predictors_brasil, vect(brasil_shp))
  
  for (i in 1:nlyr(predictors_brasil)) {
    nome_var <- names(predictors_brasil)[i]
    
    writeRaster(
      predictors_brasil[[i]],
      filename  = file.path(pasta_saida_brasil_cenario, paste0(nome_var, ".asc")),
      filetype  = "AAIGrid",
      NAflag    = -9999,
      overwrite = TRUE
    )
  }
  
  # Remover arquivos auxiliares (.prj e .aux) gerados pelo GDAL
  aux_files <- list.files(pasta_saida_brasil_cenario, pattern = "\\.(aux|prj)$", full.names = TRUE)
  if (length(aux_files) > 0) unlink(aux_files)
  
  cat("✔ Variáveis do Brasil salvas em:", pasta_saida_brasil_cenario, "\n")
  
  # ----------------------------------------------------------------------------
  # B) CORTAR E MASCARAR PARA A ÁREA NATIVA FEOW (Background de Treino - 'hist')
  # ----------------------------------------------------------------------------
  if (cenario == "hist") {
    dir.create(pasta_nativas, recursive = TRUE, showWarnings = FALSE)
    
    predictors_native <- crop(predictors, vect(area_nativa_feow))
    predictors_native <- mask(predictors_native, vect(area_nativa_feow))
    
    for (i in 1:nlyr(predictors_native)) {
      nome_var <- names(predictors_native)[i]
      
      writeRaster(
        predictors_native[[i]],
        filename  = file.path(pasta_nativas, paste0(nome_var, ".asc")),
        filetype  = "AAIGrid",
        NAflag    = -9999,
        overwrite = TRUE
      )
    }
    
    # Remover arquivos auxiliares da pasta nativas
    aux_files_nat <- list.files(pasta_nativas, pattern = "\\.(aux|prj)$", full.names = TRUE)
    if (length(aux_files_nat) > 0) unlink(aux_files_nat)
    
    cat("✔ Variáveis de treino nativo (FEOW T. petropolitanus) salvas em:", pasta_nativas, "\n")
  }
}

cat("\nProcessamento ambiental de T. petropolitanus concluído com sucesso para todos os cenários!\n")