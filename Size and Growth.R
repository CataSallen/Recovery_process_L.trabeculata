#Stats and data of Ruz et al. 2025

library(tidyverse)
library(knitr)
library(ggthemes)
library(kableExtra)
library(ggplot2)
library(readxl)
library(GGally)
library(lubridate)
library(gridExtra)
library(ggthemes)
library(scales)#https://www.statology.org/ggplot-default-colors/
library(ggpubr)
library(rstatix)
library(doBy)
library(fitdistrplus)
library(broom)
library(nlstools)
library(minpack.lm)
library(lme4)
library(lmerTest)
library(ggeffects)
library(cowplot)
library(GGally)
library(qqplotr)
library(kableExtra)
library(lmerTest)
library(broom.mixed)
library(purrr)
library(FactoMineR)
library(factoextra)
library(MuMIn)
library(car)
library(lmtest)
library(flextable)
library(officer)
library(DHARMa)
library(nlme)
library(performance)
library(sjPlot)
library(lattice)
library(glmmTMB)
library(emmeans)


#Size of all tagged kelp
Size_alltagged= read.csv("Size.csv") %>% 
  mutate(Time= case_when(MAE=="m18" ~ "18",
                         MAE=="m24" ~ "24",
                         MAE=="m30"~ "30",
                         MAE=="m36"~ "36",
                         MAE=="m42"~ "42")) %>%
  filter(Structure_measurement %in% c("Holdfast", "Total_Lenght", "Biomass"))
Size_alltagged$Management<-as.factor(Size_alltagged$Management)
Size_alltagged$Zone= factor(Size_alltagged$Zone, levels = c("North", "North-Central","Central"))
Size_alltagged$Structure_measurement= factor(Size_alltagged$Structure_measurement, levels = c("Holdfast", "Total_Lenght","Biomass"))

n_ALL=Size_alltagged %>% filter(!is.na(Size)) %>% 
  group_by(Zone, Management,Time) %>%
  summarise(N_Plant = n_distinct(Plant)) %>%
  arrange(Zone, Management, Time) %>% 
  pivot_wider(names_from = Time,
              values_from = N_Plant)

mean_Size_ALL <- Size_alltagged %>% 
  group_by(Zone, Management, Time, Structure_measurement) %>% 
  summarise(meanS = mean(Size, na.rm = TRUE), 
            se = sd(Size, na.rm = TRUE) / sqrt(length(Plant))) %>% 
  mutate(Structure_measurement = factor(Structure_measurement, 
                                        levels = c("Holdfast","Total_Lenght","Biomass")))


mean_Size_ALL$Zone <- factor(mean_Size_ALL$Zone,
                             levels = c("North","North-Central","Central"))
mean_Size_ALL$Management <- factor(mean_Size_ALL$Management,
                                   levels = c("AMERB","Open Access"),
                                   labels= c("TURF", "OA"))
mean_Size_ALL$Time <- factor(mean_Size_ALL$Time,
                             levels = c("18", "24", "30","36","42"))


PLOT_meansize2=ggplot(mean_Size_ALL, aes(y=meanS, x=Time , group=Management))+
  #geom_jitter(data = Growth_recruits_long2, aes(x = MAE, y = Size, color = Management), 
  #        width = 0.2, alpha = 0.4, size = 1.5, inherit.aes = FALSE) +
  geom_point(aes(color=Management))+
  geom_path(aes(color= Management))+ 
  geom_errorbar(aes(ymin=meanS-se, ymax= meanS+se), width=.2)+
  ylab("Mean Size")+
  xlab("Months after harvesting")+
  theme_few()+
  facet_grid(vars(Structure_measurement),vars(Zone), scales= "free")+
  scale_color_manual(values = c("OA" = "#F8766D", "TURF" = "#00BFC4"))+
  theme(legend.position = "top",
        axis.text.y = element_text(colour="black", size=20),
        axis.text.x = element_text(colour="black", size=20),
        text = element_text(size=20),
        panel.spacing.y =  unit(2, "lines"))
PLOT_meansize2##oficial!!! (31/marzo/2025)
ggsave("Size_MAE_Str2.png",width = 10, height = 10) 

#Size--------------------------------------

Size = read.csv("Crecimiento_NERC_WIDE.csv") %>% 
  filter(Structure_measurement %in% c("Holdfast", "Total_Lenght", "Biomass")) %>% 
  mutate(Management = case_when(
    Management == "Open Access" ~ "OA",
    Management == "AMERB" ~ "TURF"
  )) 

Size$Management<-as.factor(Size$Management)
Size$Zone= factor(Size$Zone, levels = c("North", "North-Central","Central"))
Size$Structure_measurement= factor(Size$Structure_measurement, levels = c("Holdfast", "Total_Lenght","Biomass"))


# Convertir a formato largo
Size_long <- Size %>% pivot_longer(cols = c(7:11),
                                   names_to = "Time",
                                   values_to = "Size") %>% 
  mutate(Time = factor(Time, levels = c("m18", "m24", "m30", "m36", "m42"))) %>% 
  mutate(Time= case_when(Time=="m18" ~ "18",
                         Time=="m24" ~ "24",
                         Time=="m30"~ "30",
                         Time=="m36"~ "36",
                         Time=="m42"~ "42"))




#2. Size analysis by monitoring-------------
#2.1. Holdfast--------------------
Holdfast18= Size_long %>% filter(Structure_measurement=="Holdfast" & Time=="18") %>% filter(!is.na(Size))
Holdfast24= Size_long %>% filter(Structure_measurement=="Holdfast" & Time=="24") %>% filter(!is.na(Size))
Holdfast30= Size_long %>% filter(Structure_measurement=="Holdfast" & Time=="30") %>% filter(!is.na(Size))
Holdfast36= Size_long %>% filter(Structure_measurement=="Holdfast" & Time=="36") %>% filter(!is.na(Size))
Holdfast42= Size_long %>% filter(Structure_measurement=="Holdfast" & Time=="42") %>% filter(!is.na(Size))

#Size analysis 18 months----------
hist(Holdfast18$Size)

hold_18 <- glmmTMB(
  Size ~ Zone -1+ Management,
  data = Holdfast18,
  family = tweedie(link = "log")
  # dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(hold_18)
Anova(hold_18)

#Analisis de residuales
res <- simulateResiduals(hold_18)
plot(res)

#Size analysis 24 months----------
hist(Holdfast24$Size)

hold_24 <- glmmTMB(
  Size ~ Zone -1+ Management,
  data = Holdfast24,
  family = tweedie(link = "log"),
  dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(hold_24)
Anova(hold_24)

#Analisis de residuales
res <- simulateResiduals(hold_24)
plot(res)


#Size analysis 30 months----------
hist(Holdfast30$Size)

hold_30 <- glmmTMB(
  Size ~ Zone-1 + Management,
  data = Holdfast30,
  family = tweedie(link = "log")
  #  dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(hold_30)
Anova(hold_30)

#Analisis de residuales
res <- simulateResiduals(hold_30)
plot(res)


#Size analysis 36 months----------
hist(Holdfast36$Size)

hold_36 <- glmmTMB(
  Size ~ Zone -1+ Management,
  data = Holdfast36,
  family = inverse.gaussian(link = "log")
  # dispformula = ~ Zone+ Management  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(hold_36)
Anova(hold_36)

#Analisis de residuales
res <- simulateResiduals(hold_36)
plot(res)


#Size analysis 42 months----------
hist(Holdfast42$Size)

hold_42 <- glmmTMB(
  Size ~ Zone-1+ Management,
  data = Holdfast42,
  family = gaussian(link = "log")
  # dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(hold_42)
Anova(hold_42)

#Analisis de residuales
res <- simulateResiduals(hold_42)
plot(res)


#2.2. Total Length-----------------
TL18= Size_long %>% filter(Structure_measurement=="Total_Lenght" & Time=="18") %>% filter(!is.na(Size))
TL24= Size_long %>% filter(Structure_measurement=="Total_Lenght" & Time=="24") %>% filter(!is.na(Size))
TL30= Size_long %>% filter(Structure_measurement=="Total_Lenght" & Time=="30") %>% filter(!is.na(Size))
TL36= Size_long %>% filter(Structure_measurement=="Total_Lenght" & Time=="36") %>% filter(!is.na(Size))
TL42= Size_long %>% filter(Structure_measurement=="Total_Lenght" & Time=="42") %>% filter(!is.na(Size))

#Size analysis 18 months----------
hist(TL18$Size)

TL_18 <- glmmTMB(
  Size ~ Zone -1+ Management,
  data = TL18,
  family = tweedie(link = "log")
  # dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(TL_18)
Anova(TL_18)

#Analisis de residuales
res <- simulateResiduals(TL_18)
plot(res)


#Size analysis 24 months----------
hist(TL24$Size)

TL_24 <- glmmTMB(
  Size ~ Zone -1+ Management,
  data = TL24,
  family = tweedie(link = "log")
  # dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(TL_24)
Anova(TL_24)

#Analisis de residuales
res <- simulateResiduals(TL_24)
plot(res)


#Size analysis 30 months----------
hist(TL30$Size)

TL_30 <- glmmTMB(
  Size ~ Zone-1+ Management,
  data = TL30,
  family = tweedie(link = "log"),
  dispformula = ~ Zone+ Management  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(TL_30)
Anova(TL_30)

#Analisis de residuales
res <- simulateResiduals(TL_30)
plot(res)

#Size analysis 36 months----------
hist(TL36$Size)

TL_36 <- glmmTMB(
  Size ~ Zone-1+ Management,
  data = TL36,
  family = gaussian(link = "log"),
  dispformula = ~ Zone+Management # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(TL_36)
Anova(TL_36)

#Analisis de residuales
res <- simulateResiduals(TL_36)
plot(res)
plot(resid(TL_36), main = "Residuos")


#Size analysis 42 months----------
hist(TL42$Size)

TL_42 <- glmmTMB(
  Size ~ Zone-1+ Management,
  data = TL42,
  family = gaussian(link = "log")
  # dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(TL_42)
Anova(TL_42)

#Analisis de residuales
res <- simulateResiduals(TL_42)
plot(res)



#2.3. Biomass-----------------
BIOM18= Size_long %>% filter(Structure_measurement=="Biomass" & Time=="18") %>% filter(!is.na(Size))
BIOM24= Size_long %>% filter(Structure_measurement=="Biomass" & Time=="24") %>% filter(!is.na(Size))
BIOM30= Size_long %>% filter(Structure_measurement=="Biomass" & Time=="30") %>% filter(!is.na(Size))
BIOM36= Size_long %>% filter(Structure_measurement=="Biomass" & Time=="36") %>% filter(!is.na(Size))
BIOM42= Size_long %>% filter(Structure_measurement=="Biomass" & Time=="42") %>% filter(!is.na(Size))

#Size analysis 18 months----------
hist(BIOM18$Size)

B_18 <- glmmTMB(
  Size ~ Zone -1+ Management,
  data = BIOM18,
  family = Gamma(link = "log")
  #dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(B_18)
Anova(B_18)

#Analisis de residuales
res <- simulateResiduals(B_18)
plot(res)


#Size analysis 24 months----------
hist(BIOM24$Size)

B_24 <- glmmTMB(
  Size ~ Zone -1+ Management,
  data = BIOM24,
  family = Gamma(link = "log"),
  dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(B_24)
Anova(B_24)

#Analisis de residuales
res <- simulateResiduals(B_24)
plot(res)


#Size analysis 30 months----------
hist(BIOM30$Size)

B_30 <- glmmTMB(
  Size ~ Zone-1+ Management,
  data = BIOM30,
  family = Gamma(link = "log"),
  dispformula = ~ Zone+ Management  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(B_30)
Anova(B_30)

#Analisis de residuales
res <- simulateResiduals(B_30)
plot(res)

#Size analysis 36 months----------
hist(BIOM36$Size)

B_36 <- glmmTMB(
  Size ~ Zone-1+ Management,
  data = BIOM36,
  family = Gamma(link = "log"),
  dispformula = ~ Zone+ Management # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(B_36)
Anova(B_36)

#Analisis de residuales
res <- simulateResiduals(B_36)
plot(res)


#Size analysis 42 months----------
hist(BIOM42$Size)

B_42 <- glmmTMB(
  Size ~ Zone-1+ Management,
  data = BIOM42,
  family = Gamma(link = "log")
  # dispformula = ~ Zone  # aquí modelas varianza diferente por Zona, puedes cambiar a Management o ~1
)
summary(B_42)
Anova(B_42)

#Analisis de residuales
res <- simulateResiduals(B_42)
plot(res)


#Growth/slopes----------------------

str(Size_long)
Size_long <- Size_long %>%
  mutate(Time = as.numeric(Time))

# Extraer el First_measure de Holdfast por planta
first_holdfast <- Size_long %>%
  filter(Structure_measurement == "Holdfast") %>%
  group_by(Zone, Management, Patch, Plant) %>%
  summarise(First_holdfast = first(First_measure), .groups = "drop")

# Unir este valor a la base original
Size_long_corrected <- Size_long %>%
  left_join(first_holdfast, by = c("Zone", "Management", "Patch", "Plant")) %>%
  mutate(First_measure = First_holdfast) %>%
  dplyr::select(-First_holdfast)

# Agrupar correctamente y ajustar modelo por individuo
Size_clean <- Size_long_corrected %>%
  filter(!is.na(Size))
plant_counts <- Size_clean %>%
  group_by(Zone, Management, Patch, Plant, Structure_measurement) %>%
  summarise(n_mediciones = n(), .groups = "drop")

plants_valid <- plant_counts %>%
  filter(n_mediciones >= 3)

Size_filtered <- Size_clean %>%
  inner_join(plants_valid,
             by = c("Zone", "Management", "Patch", "Plant", "Structure_measurement"))
write.csv(Size_filtered, "selected_for_GR.csv")
slopes <- Size_filtered %>%
  group_by(Zone, Management, Patch, Plant, First_measure, Structure_measurement) %>%
  nest() %>%
  mutate(
    n = map_int(data, ~ sum(!is.na(.x$Time) & !is.na(.x$Size))),
    model = map(data, ~ lm(Size ~ Time, data = .x)),
    tidy_model = map(model, tidy)
  ) %>%
  unnest(tidy_model) %>%
  filter(term == "Time", !is.na(std.error)) %>%
  rename(Slope = estimate)


holdfast_slopes=slopes %>% filter(Structure_measurement=="Holdfast")
length_slopes=slopes %>% filter(Structure_measurement=="Total_Lenght")
biomass_slopes=slopes %>% filter(Structure_measurement=="Biomass")


# Modelo base
reg_Hold<- lm(Slope ~ First_measure+ Zone+ Management, data = holdfast_slopes)
summary(reg_Hold)
Anova(reg_Hold)

#Analisis de residuales
res <- simulateResiduals(reg_Hold)
plot(res)

reg_TL<- lm(Slope ~ First_measure+ Zone+ Management , data = length_slopes)
summary(reg_TL)
Anova(reg_TL)
#Analisis de residuales
res <- simulateResiduals(reg_TL)
plot(res)

reg_Biom<- lm(Slope ~ First_measure+ Zone+ Management , data = biomass_slopes)
summary(reg_Biom)
Anova(reg_Biom)

res <- simulateResiduals(reg_Biom)
plot(res)



##coeficientes ajustados para visualizar las diferencias
# Coeficientes ajustados
# Instalar y cargar el paquete si no lo tienes


# Obtener coeficientes ajustados con errores estándar y valores p
# Efectos ajustados para Zone y Management, controlando por First_measure
emm_Hold <- emmeans(reg_Hold, ~ Zone + Management)
emm_TL   <- emmeans(reg_TL, ~ Zone + Management)
emm_Biom <- emmeans(reg_Biom, ~ Zone + Management)
#tabla anova
anova_hold <- extraer_anova(reg_Hold, "reg_Hold", "Holdfast")
anova_TL   <- extraer_anova(reg_TL, "reg_TL", "Length")
anova_B    <- extraer_anova(reg_Biom, "reg_Biom", "Biomass")


# Unir todos los resultados
tabla_anova <- bind_rows(anova_hold, anova_TL, anova_B) %>%
  mutate(`Pr(>F)` = ifelse(`Pr(>F)` < 0.001, "< 0.001", round(`Pr(>F)`, 3))) %>% 
  dplyr::select("Estructura","Factor", "Df", "Sum Sq", "Pr(>F)")

# Revisar tabla
print(tabla_anova)
write.csv(tabla_anova, "Anova results growth.csv")


# Gráfico de efectos ajustados

# Convertimos los emmeans en data.frames
df_Hold <- as.data.frame(emm_Hold) %>% mutate(response = "Holdfast")
df_TL   <- as.data.frame(emm_TL)   %>% mutate(response = "Length")
df_Biom <- as.data.frame(emm_Biom) %>% mutate(response = "Biomass")

# Unimos todos
all_effects <- bind_rows(df_Hold, df_TL, df_Biom)
all_effects$response= factor(all_effects$response, levels = c("Holdfast", "Length","Biomass"))
all_effects <- all_effects %>% 
  mutate(response = case_when(response =="Holdfast"~ "Holdfast diameter (cm)",
                              response =="Length" ~ "Total Length (cm)",
                              response == "Biomass" ~ "Biomass (kg)"))

all_effects$response<-factor(levels = c("Holdfast diameter (cm)","Total Length (cm)","Biomass (kg)"),all_effects$response)

# Graficamos
ggplot(all_effects, aes(x = Zone, y = emmean, fill = Management)) +
  geom_point(position = position_dodge(width = 0.8), 
             shape = 21, size = 4, color = "black") +
  geom_errorbar(aes(ymin = emmean - SE, ymax = emmean + SE),
                width = 0.2, position = position_dodge(width = 0.8)) +
  facet_wrap(~response, nrow = 1, scales = "free_y") +
  theme_few() +
  labs(y = "Monthly growth rate", x = "Zones", fill = "Management") +
  theme(
    legend.position = "top",
    axis.text.y = element_text(colour = "black", size = 16),
    axis.text.x = element_text(colour = "black", size = 12),
    text = element_text(size = 16)
  )


ggsave("Individual_growth.png",width = 10, height = 5)





