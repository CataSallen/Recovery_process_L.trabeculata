#TEMPERATURA
## Datos satelitales MUR/diario/ resolución espacial 1 Km2
library(tidyverse)
library(readxl)
library(ggthemes)
temp<- read_excel("sst.xlsx") %>% 
  mutate(Date = make_date(Year, Month, Day)) %>% 
  pivot_longer(cols = IGA:LM, names_to = "Site", values_to = "Temperature") %>% 
  mutate(Zone= case_when(Site=="IGA"~ "North",
                         Site=="PV"~ "North",
                         Site=="CHATURF"~ "North-Central",
                         Site=="CHAOA"~ "North-Central",
                         Site=="LM"~ "Central",
                         Site=="LB"~ "Central"),
         Management= case_when(Site=="IGA"~ "TURF",
                               Site=="PV"~ "OA",
                               Site=="CHATURF"~ "TURF",
                               Site=="CHAOA"~ "OA",
                               Site=="LM"~ "OA",
                               Site=="LB"~ "TURF"))
temp$Zone<- factor(temp$Zone, levels = c("North", "North-Central","Central"))

Temp_daily_mean <- temp %>% 
  group_by(Date, Zone, Management) %>%
  summarise(Daily_Avg_Temp = mean(Temperature, na.rm = TRUE), .groups = "drop")

fechas_lineas <- as.Date(c("2021-04-01", "2021-10-01",
                           "2022-04-01", "2022-10-01",
                           "2023-02-01"))

# Crear el gráfico
ggplot(Temp_daily_mean, aes(x = Date, y = Daily_Avg_Temp, color=Management)) +
  geom_line() +
  # Añadir líneas verticales
  #geom_vline(xintercept = fechas_lineas, linetype = "dashed", color = "gray30") +
  labs(
    x = "Date",
    y = "Average Temperature (ºC)") +
  facet_grid(Zone~., scales= "fixed") +
  scale_color_manual(values = c("OA" = "#F8766D", "TURF" = "#00BFC4")) +
  theme_few() +
  theme(legend.position = "top",
        axis.text.y = element_text(colour="black", size=12),
        text = element_text(size=16))
ggsave("temperature.png",width = 5, height = 7) 


#Data Temperature for the paper
#mean by zone

mean_zone= Temp_daily_mean %>% 
  group_by(Zone) %>% 
  summarise(mean_temp= mean(Daily_Avg_Temp),
            se=sd(Daily_Avg_Temp)/sqrt(n()));mean_zone






#
dif_temp = temp %>%
  filter(Site %in% c("IGA", "LB")) %>%
  dplyr::select(Site, Temperature, Date) %>%
  pivot_wider(names_from = Site, values_from = "Temperature") %>%
  reframe(Date = Date, DIFF = IGA - LB) %>% 
  summarise(mean_dff=mean(DIFF))


ggplot(dif_temp, aes(x = Date, y = DIFF)) +
  geom_line() +
  labs(y = NULL) +
  theme_minimal()


##otros datos
#Días con temperaturas "altas" por zona (≥ percentil 90 global):
umbral_alto <- quantile(temp$Temperature, 0.9, na.rm = TRUE)

temp %>%
  filter(Temperature >= umbral_alto) %>%
  group_by(Zone) %>%
  summarise(N_dias_altos = n_distinct(Date))

