# Script para resolución de la actividad grupal de R

setwd("~/Documentos/MasterBioinformatica/1Q/R_CienciasSalud/Actividades/Actividad 3 grupal/mubio02_act3/Base_de_datos_Los_Simpson")

#### Semilla para garantizar reproducibilidad de los resultados
set.seed(2001)

# no sé cuáles se necesitarán después, HAY QUE IR ACTUALIZÁNDOLO
library(dplyr)
library(gtsummary)
library(nortest)
library(ggplot2)
library(stats)
library(tidyr)
library(tidyverse)
library(factoextra)
library(pheatmap)
library(broom)
library(pROC)

#### ============================================================
#### PASO 1: CARGAR Y LIMPIAR DATOS
#### ============================================================

# Aqui cargamos la base de datos
f <- list.files(pattern="Basededatos_LosSimpson_completa.csv", ignore.case=TRUE)[1]
df <- read.csv(f, fileEncoding="UTF-8-BOM", check.names=FALSE)

# Limpiamos los datos (miramos si alguna columna de genes tiene valores NA)

genes_df <- df %>% select(ADCY3:UHMK1)
colSums(is.na(genes_df))
# No debemos limpiar los datos porque no hay ningún gen con valores NA

#### ============================================================
#### PASO 2: ANÁLISIS DE NORMALIDAD CON SHAPIRO-WILK PORQUE HAY 59 OBSERVACIONES
#### ============================================================

shapiro_wilk <- genes_df %>%
  pivot_longer(everything(), names_to="gen", values_to="expr") %>%
  group_by(gen) %>%
  summarise(p_value = shapiro.test(expr)$p.value, .groups="drop") %>%
  mutate(normal_aprox = ifelse(p_value > 0.05, "SI", "NO"))

table(shapiro_wilk$normal_aprox)
# Todos los genes presentan una distribución NO NORMAL, ya que el p.valor es menor a 0.05.


#### ============================================================
#### PASO 3. Análisis de Componentes Principales (PCA)
#### ============================================================

x_pca <- genes_df
pca <- prcomp(x_pca, center = TRUE, scale. = TRUE) # aqui tambien se centran y se escalan las variables antes del PCA
summary(pca) #con esto se sabe la desviación estandar que explica cada componente y la proporcion acumulada

scores <- as.data.frame(pca$x[,1:6]) # se extran los scores de las primeras seis componentes principales
colnames(scores) <- paste0("PC",1:6)
df_pca <- bind_cols(genes_df, scores) # se agregan los scores de las primeras seis componentes principales al dataframe

fviz_eig(pca, addlabels = TRUE, ylim = c(0, 20)) # la varianza explicada por cada una de las dimensiones no es muy grande. Esto es el scree plot.
# El scree plot no presenta un codo claro, por lo que no está claro cuántos componentes principales debemos retener para la interpretación

var <- get_pca_var(pca) #Se extrae información sobre las variables: coordenadas, contribuciones y cos2.
head(var$contrib) # aqui solo es la tabla de la contribución de cada gen sobre los componentes
head(var$coord) # coordenadas de las variables en el espacio PCA (las 6 primeras)
head(var$cos2) # calidad de representación de las variables

#### ============================================================
####  PASO 4. Visualización y clustering
#### ============================================================

fviz_pca_var(pca)
# El mapa de variables permite interpretar la relación entre variables y su contribución a los componentes principales.
# El mapa de variables muestra la relación entre las variables originales (los genes proporcionados) y los dos primeros componentes principales.
# El mapa de variables muestra una gran diversidad ya que hay muchos genes que se proyectan en distintas direcciones.
# Por ejemplo, LEPR y SH2B se proyectan en la misma direccion sobre la dimension 1, indicando una fuerte correlacion positiva.
# NTRK y CADM2 se asocian principalmente con dimensión 2.
# Hay otros genes que están más próximos al origen, lo que indica una contribución más moderada a los dos primeros componentes. 
# Vectores más largos indican mayor contribución. 
# Este es el gráfico en negro

fviz_pca_var(
  pca, 
  col.var="cos2",
  gradient.cols = c("blue", "yellow", "red"),
  repel = TRUE
) +
  ggtitle("PCA - Variables (cos2)") +
  theme_classic()
# Mapa de las variables pero coloreado según la calidad de representación (cos2). 
# El cos2 indica la calidad de representación de cada variable en el plano factorial mostrado.

#INDIVIDUOS
ind <- get_pca_ind(pca)
### Se extraen los resultados asociados a los individuos.

head(ind$coord)
### Coordenadas de los individuos en el espacio PCA.

head(ind$cos2)
### Calidad de representación de los individuos.

head(ind$contrib)
### Contribución de los individuos a los componentes.

fviz_pca_ind(pca, geom="point") +
  ggtitle("PCA - Individuos") +
  theme_classic()
# Representación básica de los individuos en el plano PCA. La dimensión 1 separa 2 individuos del resto y en la dimensión 2 hay 50-50 individuos. No separan muy bien.

fviz_pca_ind(pca, col.ind = "cos2",
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE)
# Individuos coloreados según su calidad de representación.
# Los individuos alejados del origen presentan valores elevados de cos², por lo que están bien representados en el plano factorial.

IMC <- with(df,
            ifelse(imc_kg_m2 < 25, "Normal",
                   ifelse(imc_kg_m2 < 30, "Sobrepeso",
                          "Obesidad")))
# Aqui creo un data frame categorizando la variable de IMC en normal, sobrepeso y obesidad

fviz_pca_ind(
  pca,
  geom.ind = "point",
  col.ind = IMC,  # variable EXTERNA
  palette = c("Normal" = "blue",
              "Sobrepeso" = "orange",
              "Obesidad" = "red"),
  addEllipses = TRUE,
  legend.title = "Categoría IMC"
) +
  ggtitle("PCA (genes) – individuos coloreados por IMC") +
  theme_classic()
# Aqui he graficado los individuos en las dos primeras componentes coloreados por categoria de IMC



# Agrupación de variables. CLUSTERING de variables basado en sus coordenadas PCA (3 clusters)
km_pca <- kmeans(df_pca %>% select(PC1:PC6), centers = 3, nstart = 25)

# Visualización del clustering
fviz_cluster(km_pca,
             data = df_pca %>% select(PC1:PC6),
             geom = "point",
             ellipse.type = "norm") +
  theme_classic()
# Estas dos dimensiones no separan bien los 3 clústeres. El clúster 3 aborda todo.
# El mapa de variables muestra la agrupación de las variables en clústeres en función de su comportamiento en el espacio definido por los dos primeros componentes.


#### ============================================================
####  PASO 5. Visualización y clustering
#### ============================================================


#Heatmap con los datos crudos de los genes para observar previamente a la realizacion de los 
#estadisticos las correlaciones entre genes.

pheatmap(
  genes_df,
  scale = "row",
  show_rownames = FALSE,
  border_color = "black",
  color = colorRampPalette(c("blue","white","red"))(100),
  legend = TRUE,
  fontsize = 9,
  main= "Heatmap datos de los genes crudos"
)


#Realizacion del heatmap con las correlaciones de Spearman entre las variables
#génicas y los primeros seis componentes principales.

cor_matrix <- cor(genes_df, scores, method = "spearman")
pheatmap(cor_matrix, 
         cluster_cols = FALSE,  
         cluster_rows = TRUE,    
         color = colorRampPalette(c("blue", "white", "red"))(100),
         main = "Correlación de Spearman (Genes vs PCs)")


#### ============================================================
####  PASO 6. TABLAS DESCRIPTIVAS POR TERCILES
#### ============================================================

# 1. Calcular terciles para las primeras 3 componentes
df_final <- df_pca %>%
  mutate(
    PC1_t = cut(PC1, breaks = quantile(PC1, probs = seq(0, 1, 1/3)), 
                labels = c("t1", "t2", "t3"), include.lowest = TRUE),
    PC2_t = cut(PC2, breaks = quantile(PC2, probs = seq(0, 1, 1/3)), 
                labels = c("t1", "t2", "t3"), include.lowest = TRUE),
    PC3_t = cut(PC3, breaks = quantile(PC3, probs = seq(0, 1, 1/3)), 
                labels = c("t1", "t2", "t3"), include.lowest = TRUE)
  )

# 2. Crear tabla descriptiva para PC1
# Repetimos este proceso para PC2_t y PC3_t
tabla_pc1 <- df_final %>%
  select(ADCY3:UHMK1, PC1_t) %>%
  tbl_summary(
    by = PC1_t,
    statistic = list(all_continuous() ~ "{median} ({p25}, {p75})"), # No paramétricas
    digits = list(all_continuous() ~ 1) # 1 decimal según pautas
  ) %>%
  add_p(test = list(all_continuous() ~ "kruskal.test")) %>% # Test no paramétrico
  modify_header(label = "**Gen**") %>%
  bold_labels()

tabla_pc1



tabla_pc2 <- df_final %>%
  select(ADCY3:UHMK1, PC2_t) %>%
  tbl_summary(
    by = PC2_t,
    statistic = list(all_continuous() ~ "{median} ({p25}, {p75})"), # No paramétricas
    digits = list(all_continuous() ~ 1) # 1 decimal según pautas
  ) %>%
  add_p(test = list(all_continuous() ~ "kruskal.test")) %>% # Test no paramétrico
  modify_header(label = "**Gen**") %>%
  bold_labels()

tabla_pc2



tabla_pc3 <- df_final %>%
  select(ADCY3:UHMK1, PC3_t) %>%
  tbl_summary(
    by = PC3_t,
    statistic = list(all_continuous() ~ "{median} ({p25}, {p75})"), # No paramétricas
    digits = list(all_continuous() ~ 1) # 1 decimal según pautas
  ) %>%
  add_p(test = list(all_continuous() ~ "kruskal.test")) %>% # Test no paramétrico
  modify_header(label = "**Gen**") %>%
  bold_labels()

tabla_pc3



