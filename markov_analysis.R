#Kelp transition/ markov

library(msm)
library(dplyr)
library(readxl)
library(ggplot2)
library(reshape2)
library(tidyverse)
library(markovchain)

#1. Preparar los datos/ NO RUN-----------------------------------------------
data_markov <- read.csv("Crecimiento_NERC.csv", sep = ";") %>%
  dplyr::select(Zone,Management,Monitoring,Patch,Plant,Holdfast) %>% 
  mutate(Stage = case_when(
    Holdfast >= 0.1 & Holdfast < 5 ~ 1,       # Recluta
    Holdfast >= 5 & Holdfast < 10 ~ 2, # Juvenil
    Holdfast >= 10 & Holdfast < 20 ~ 3, # Adulto
    Holdfast >= 20 ~ 4,     # Cosechable
    Holdfast == 0 ~ 5,
    TRUE ~ NA_real_
  )) %>% 
  dplyr::select(-Holdfast) %>% 
  pivot_wider(names_from = Monitoring,
              values_from = Stage,
              ) 
#write.csv(data_markov,"data_markov.csv")

#RUN from here
#2. Data Probability------------------------------------------------------------------
#A partir de esta planilla estime manualmente las probabilidades por monitoreo (cada 6 meses, durante 2 años)
Probability <- read.csv("Probability.csv", sep=";")
Probability$Management<-gsub("AMERB", "TURF", Probability$Management)

# Separar los stages en "from" y "to"
Transition_prob <- Probability %>%
  separate(Stages, into = c("From", "To"), sep = "-") %>%
  rowwise() %>%
  mutate(Average = mean(c(`X6`, `X12`, `X18`, `X24`), na.rm = TRUE)) %>%
  ungroup() %>% 
  dplyr::select(-`X6`, -`X12`,- `X18`,- `X24`)
Transition_prob<-as.data.frame(Transition_prob)
Transition_prob <- na.omit(Transition_prob)

Transition_prob$Zone<-as.factor(Transition_prob$Zone)
Transition_prob$Management<-as.factor(Transition_prob$Management)
Transition_prob$From<-as.factor(Transition_prob$From)
Transition_prob$To<-as.factor(Transition_prob$To)

str(Transition_prob)
N_TURF= Transition_prob %>% filter(Zone=="North" & Management=="TURF")
NC_TURF=Transition_prob %>% filter(Zone=="North-Central" & Management=="TURF")
C_TURF=Transition_prob %>% filter(Zone=="Central" & Management=="TURF")
N_OA=Transition_prob %>% filter(Zone=="North" & Management=="OA")#10
NC_OA=Transition_prob %>% filter(Zone=="North-Central" & Management=="OA")
C_OA=Transition_prob %>% filter(Zone=="Central" & Management=="OA")#12

# Definimos los estados en la cadena de Markov
states <- c("recruit","juvenile","adult", "harvestable","dead")
# Crear una matriz vacía de transiciones
transition_matrix <- matrix(0, nrow=5, ncol=5, dimnames=list(states, states))

# Llenamos la matriz de transiciones con los valores de la columna "Average" de Transition_prob
for(i in 1:nrow(NC_OA)){
  from_state <- as.character(NC_OA$From[i])
  to_state <- as.character(NC_OA$To[i])
  avg_prob <- NC_OA$Average[i]
  
  # Asignar la probabilidad promedio a la matriz de transiciones
  transition_matrix[from_state, to_state] <- avg_prob
}
# Normalizar la matriz de transiciones para que cada fila sume 1
transition_matrix_normalized <- transition_matrix


for(i in 1:nrow(transition_matrix_normalized)){
  row_sum <- sum(transition_matrix_normalized[i, ])
  if(row_sum > 0) {  # Asegurarse de que la fila no tenga suma 0
    transition_matrix_normalized[i, ] <- transition_matrix_normalized[i, ] / row_sum
  }
}
# Añadir la transición desde "dead" a "dead"
transition_matrix_normalized["dead", "dead"] <- 1
# Ver la matriz de transiciones normalizada
print(transition_matrix_normalized)
# Verificar que las filas sumen 1
row_sums <- rowSums(transition_matrix_normalized)
print(row_sums)

# Crear la cadena de Markov con la matriz normalizada
mc <- new("markovchain", transitionMatrix=transition_matrix_normalized, states=states, name="Cadena de Markov")
# Resumen de la cadena de Markov
summary(mc)

# Graficar la cadena de Markov
plot(mc, main="Cadena de Markov: Probabilidades de Transición Promedio")

# Crear un layout manual para posicionar los estados
layout_matrix <- matrix(c(
  0.1, 0.9,  # recruit
  0.3, 0.7,  # juvenile
  0.5, 0.5,  # adult
  0.7, 0.3,  # harvestable
  0.9, 0.1   # dead
), ncol=2, byrow=TRUE)

plot(mc, main="Cadena de Markov: Probabilidades de Transición Promedio",
     layout=layout_matrix, 
     edge.arrow.size=0.5,  # Tamaño de las flechas
     vertex.size=30,       # Tamaño de los nodos
     vertex.label.cex=1.2, # Tamaño de las etiquetas de los nodos
     vertex.color="lightblue") # Color de los nodos


#Central OA ...CASO ESPECIAL
C_OA= C_OA %>% filter(To!="harvestable")
states_reduced <- c("recruit", "juvenile", "adult","dead")
transition_matrix <- matrix(0, nrow=4, ncol=4, dimnames=list(states_reduced, states_reduced))

# Llenamos la matriz de transiciones con los valores de la columna "Average" de Transition_prob
for(i in 1:nrow(C_OA)){
  from_state <- as.character(C_OA$From[i])
  to_state <- as.character(C_OA$To[i])
  avg_prob <- C_OA$Average[i]
  
  # Asignar la probabilidad promedio a la matriz de transiciones
  transition_matrix[from_state, to_state] <- avg_prob
}
# Normalizar la matriz de transiciones para que cada fila sume 1
transition_matrix_normalized <- transition_matrix


for(i in 1:nrow(transition_matrix_normalized)){
  row_sum <- sum(transition_matrix_normalized[i, ])
  if(row_sum > 0) {  # Asegurarse de que la fila no tenga suma 0
    transition_matrix_normalized[i, ] <- transition_matrix_normalized[i, ] / row_sum
  }
}
# Añadir la transición desde "dead" a "dead"
transition_matrix_normalized["dead", "dead"] <- 1
# Ver la matriz de transiciones normalizada
print(transition_matrix_normalized)
# Verificar que las filas sumen 1
row_sums <- rowSums(transition_matrix_normalized)
print(row_sums)

transition_matrix_reduced <- transition_matrix_normalized[states_reduced, states_reduced]
row_sums <- rowSums(transition_matrix_reduced)
print(row_sums)
# Crear la cadena de Markov con la matriz normalizada
mc <- new("markovchain", transitionMatrix=transition_matrix_reduced, states=states_reduced, name="Cadena de Markov")
# Resumen de la cadena de Markov
summary(mc)

# Graficar la cadena de Markov
plot(mc, main="Cadena de Markov: Probabilidades de Transición Promedio")


###JUNTAMOS LOS RESULTADOS.-------------------NOT RUN--------
# Lista de dataframes con los sitios
sites <- list(N_TURF = N_TURF, NC_TURF = NC_TURF, C_TURF = C_TURF, 
              N_OA = N_OA, NC_OA = NC_OA)

# Definir los estados
states <- c("recruit", "juvenile", "adult", "harvestable", "dead")

# Crear un dataframe vacío para almacenar los resultados
all_transitions <- data.frame(Site = character(), From = character(), To = character(), 
                              Probability = numeric(), stringsAsFactors = FALSE)

# Iterar sobre los sitios
for (site_name in names(sites)) {
  site_data <- sites[[site_name]]  # Extraer el dataframe actual
  
  # Crear una matriz de transiciones vacía
  transition_matrix <- matrix(0, nrow = length(states), ncol = length(states), dimnames = list(states, states))
  
  # Llenar la matriz con las probabilidades promedio
  for (i in 1:nrow(site_data)) {
    from_state <- as.character(site_data$From[i])
    to_state <- as.character(site_data$To[i])
    avg_prob <- site_data$Average[i]
    transition_matrix[from_state, to_state] <- avg_prob
  }
  
  # Normalizar la matriz para que cada fila sume 1
  transition_matrix_normalized <- transition_matrix
  for (i in 1:nrow(transition_matrix_normalized)) {
    row_sum <- sum(transition_matrix_normalized[i, ])
    if (row_sum > 0) {
      transition_matrix_normalized[i, ] <- transition_matrix_normalized[i, ] / row_sum
    }
  }
  
  # Añadir la transición desde "dead" a "dead"
  transition_matrix_normalized["dead", "dead"] <- 1
  
  # Convertir la matriz de transiciones a un formato largo para agregar a la tabla
  transition_df <- as.data.frame(as.table(transition_matrix_normalized))
  colnames(transition_df) <- c("From", "To", "Probability")
  transition_df$Site <- site_name  # Añadir el nombre del sitio
  
  # Combinar con el dataframe final
  all_transitions <- rbind(all_transitions, transition_df)
}

# Ver la tabla consolidada
print(all_transitions)

# Guardar la tabla en un archivo CSV
write.csv(all_transitions, "Markov_Transition_Probabilities.csv", row.names = FALSE)




#Analisis de las probabilidades (Markov_Transition_Probabilities)

mc_prob<- read.csv("Markov_Transition_Probabilities.csv", sep=";")
str(mc_prob)

