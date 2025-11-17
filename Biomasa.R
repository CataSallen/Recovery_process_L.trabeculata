##BIOMASA
library(tidyverse)
library(knitr)
library(kableExtra)
library(ggplot2)
library(GGally)
library(broom)
library(fitdistrplus)
library(cowplot)
library(corrplot)
library(vegan)
library(qqplotr)
library(car)


##Model to estimate total biomass 
Morfo_Matrix<- read.csv("Morfo_Matriz_trabeculata.csv", sep=";") %>% 
  mutate(Zone= case_when(Site=="Isla Grande de Atacama" | Site=="Puerto Viejo" ~ "North",
                         Site=="Chanaral TURF" | Site=="Chanaral OA" ~ "North-Central",
                         Site=="Los Molles" | Site=="La Ballena" ~ "Central")) %>% 
  dplyr::select("Zone","Site","Management","TW_sum","Diam_Holdfast","High_Holdfast",
                "Stipes","First_bif","Diam_stipes","LT_stipes","Dichot_stipes",
                "LT","rel_Holdfast_LengthStipe") 
 
str(Morfo_Matrix)
Morfo_Matrix$Stipes<-as.numeric(Morfo_Matrix$Stipes)
col_factor <- c("Zone", "Site","Management")  # Especifica las columnas que quieres convertir
Morfo_Matrix[col_factor] <- lapply(Morfo_Matrix[col_factor], as.factor)



#Modelo de biomasa y morfologia-----------------------------------------------------
##Seleccion de varibles morfologicas: elimnamos las autocorrelacionadas
correlation<-Morfo_Matrix %>% 
  dplyr::select(-Site,-Zone) %>% 
  dplyr::rename(Holdfast_height=High_Holdfast,
         Stipes_num=Stipes, 
         First_dich=First_bif,
         Stipes_lenght= LT_stipes,
         Total_Length=LT)

ggplot (correlation, aes(x=Diam_Holdfast, y= TW_sum))+
  geom_point()+
  geom_smooth()
mean_weight= correlation %>% 
  filter(Diam_Holdfast > 20) %>% filter(TW_sum !=18.7000 ) %>% 
  dplyr::summarise(mean=mean(TW_sum))

ggpairs(data=correlation, mapping = aes(col= Management), 
        lower=list(continuous = wrap("smooth", method = "lm")))+
  theme_bw()+ 
  theme(strip.background=element_rect(colour = "black", fill = "white"),
       strip.text = element_text(size=12)) 

##Seleccion de variables= HD, TL, SL, FL, S, FD
correlation2<-Morfo_Matrix %>% 
  dplyr::select(-Site,-Zone,-Management,-rel_Holdfast_LengthStipe) %>% 
  rename(Holdfast_diam=Diam_Holdfast,
         Holdfast_height=High_Holdfast,
         Stipes_num=Stipes,
         Stipes_diam=Diam_stipes,
         First_dich=First_bif,
         Stipes_lenght= LT_stipes,
         Total_length=LT,
         Total_weight= TW_sum,
         Dichot_num=Dichot_stipes)

corrplot(cor(correlation2, use= "complete.obs"),
         type="lower", method="ellipse", tl.pos="tp", diag=F, addCoef.col = "darkgrey")
#ggsave("autocorrelation.png")
dev.off()

#Distribución de la variable respuesta--------------------------------------
hist(Morfo_Matrix$TW_sum)
normal=fitdist(Morfo_Matrix$TW_sum,"norm")
lognormal=fitdist(Morfo_Matrix$TW_sum,"lnorm")
gamma=fitdist(Morfo_Matrix$TW_sum,"gamma")

cdf.Shannon=cdfcomp(list(lognormal,normal, gamma), main="", legendtext =c("lognormal","normal","gama"),
                    fitcol = c("red","blue", "green"), plotstyle ="ggplot")+
  geom_line(linewidth=1.2)+
  theme(axis.title=element_text(size=18), 
        axis.text = element_text(size=16), 
        legend.position = "right")+
  xlab("Density")

qq.Shannon=qqcomp(list(lognormal,normal, gamma), main="",fitcol = c("red","blue", "green"), plotstyle 	="ggplot")+
  geom_line(linewidth=1.2)+
  theme_bw()+
  theme(axis.title=element_text(size=18), 
        axis.text = element_text(size=16),
        legend.position ="none")

dens.Shannon=ggplot(data=Morfo_Matrix, aes(x=TW_sum))+ 
  geom_density(col="black", size=1.2)+
  theme_bw()+
  labs(x="Total Weight",y="Densidad")+
  theme(axis.text = element_text(size=16),
        axis.title=element_text(size=18),
        legend.text = element_text(size=18),
        legend.position ="left")

panel = plot_grid(dens.Shannon, qq.Shannon, cdf.Shannon,ncol = 3)

final_plot = plot_grid(
  draw_label("A)", x = 0.02, y = 0.98, hjust = 0, vjust = 1, size = 20),
  draw_label("B)", x = 0.02, y = 0.98, hjust = 0, vjust = 1, size = 20),
  draw_label("C)", x = 0.02, y = 0.98, hjust = 0, vjust = 1, size = 20),
  panel,
  ncol = 1, rel_heights = c(0.1, 1)
)

print(final_plot)

gofstat(list(normal,lognormal, gamma), 
        fitnames = c("normal","Lognormal","gamma"))[12]

cdf.m1=cdfcomp(list(norm,lognorm, gamma))

#####tenemos un mejor ajuste para la distribución gamma o lognormal 

#Modelos candidatos------------------------------------------------------------
Morfo_Matrix<- Morfo_Matrix %>% filter(!is.na(LT))
Morfo_Matrix<- Morfo_Matrix %>% filter(!is.na(LT_stipes))
Morfo_Matrix<- Morfo_Matrix %>% filter(!is.na(Dichot_stipes))
Morfo_Matrix<- na.omit(Morfo_Matrix)


##GLM GAMMA-------------
### Modelos estadistico usando LT_stipes
names(Morfo_Matrix)
m1=glm(TW_sum~Diam_Holdfast+LT_stipes+Stipes+First_bif,
       Gamma(link = "log"), data=Morfo_Matrix)

anova(m1, test="Chi")

###Simplificacion del modelo inicial
m2=step(m1, direction="both")
summary(m2)
anova(m2, test="Chi")  


###Modelos estadistico usando LT
m3= glm(TW_sum~Diam_Holdfast+LT+Stipes+First_bif, 
        Gamma(link = "log"), data=Morfo_Matrix)
anova(m3, test="Chi")

###Simplificacion del modelo inicial
m4=step(m3, direction="both")
summary(m4)
anova(m2, test="Chi") 

###autocorrelación de m2 y m4
vif_values_m2 <- vif(m2)
vif_values_m4 <- vif(m4)

###R2 de McFadden: m2 y m4
1-(m2$deviance/m2$null.deviance)#m2= 0.7935
1-(m4$deviance/m4$null.deviance)#m4= 0.7781

###Seleccion de modelos gamma

M2 <- glance(m2) %>% dplyr::select(AIC,deviance) %>% mutate(Modelo = "m2")
M4 <- glance(m4) %>% dplyr::select(AIC,deviance) %>% mutate(Modelo = "m4")

Modelos_gamma<- bind_rows(M2,M4) %>% 
  arrange(AIC) %>% mutate(DeltaAIC = AIC -min(AIC))##MEJOR MODELO = m2 (TW_sum ~ Diam_Holdfast + LT_stipes + Stipes)

##Residuales
res.m2G=augment(m2)
qq.res.m2G=ggplot(data=res.m2G, mapping=aes(sample = .std.resid)) + 
  stat_qq_point()+
  theme_bw()+
  stat_qq_line()+
  stat_qq_band(alpha=0.3)+
  labs(x = "Theoretical Quantiles", y = "Sample Quantiles")+
  theme(axis.title=element_text(size=18), 
        axis.text = element_text(size=16))
###Residuales vs fitted
res.fit.res.m2G= ggplot(data=res.m2G, aes(x=.fitted,y=.std.resid))+ 
  geom_point(size=2)+
  geom_hline(yintercept =0,linetype = 2, size=1.2)+
  theme_bw()+ 
  labs(x="Fitted",y="Residuales")+
  theme(axis.title=element_text(size=18), 
        axis.text = element_text(size=16),
        legend.position = "none")

##efectos
ggcoef(m2,exclude_intercept=T,errorbar_height=.2, sort = "ascending")+
  geom_point(aes(size=10),col="red")+
  theme_classic()+
  theme(legend.position="none",
        axis.text=element_text(size=16),
        axis.title=element_text(size=18))


##LM LOG-------------
### Modelos estadistico usando LT_stipes Diam_Holdfast+LT_stipes+Stipes+First_bif
m5 <- lm(log(TW_sum) ~ log(Diam_Holdfast) + Stipes + log(LT_stipes)+log(First_bif), data = Morfo_Matrix)
summary(m5)
# Simplificacion del modelo
m6=step(m5, direction="both")
summary(m6)
anova(m6, test="Chi") 


### Modelo estadistico usando LT
m7 =lm(log(TW_sum) ~ log(Diam_Holdfast) + Stipes + log(LT)+log(First_bif), data = Morfo_Matrix)
summary(m5)
# Simplificacion del modelo
m8=step(m7, direction="both")
summary(m8)
anova(m8, test="Chi") 

###autocorrelación de m6 y m8
vif_values <- vif(m6)
vif_values <- vif(m8)

###Seleccion de modelos gamma
M6 <- glance(m6) %>% dplyr::select(AIC,r.squared) %>% mutate(Modelo = "m6")
M8 <- glance(m8) %>% dplyr::select(AIC,r.squared) %>% mutate(Modelo = "m8")

Modelos_log<- bind_rows(M6,M8) %>% 
  arrange(AIC) %>% mutate(DeltaAIC = AIC -min(AIC))##MEJOR MODELO = m2 (TW_sum ~ Diam_Holdfast + LT_stipes + Stipes)

##Residuales
res.m2G=augment(m8)
qq.res.m2G=ggplot(data=res.m2G, mapping=aes(sample = .std.resid)) + 
  stat_qq_point()+
  theme_bw()+
  stat_qq_line()+
  stat_qq_band(alpha=0.3)+
  labs(x = "Theoretical Quantiles", y = "Sample Quantiles")+
  theme(axis.title=element_text(size=18), 
        axis.text = element_text(size=16))
###Residuales vs fitted
res.fit.res.m2G= ggplot(data=res.m2G, aes(x=.fitted,y=.std.resid))+ 
  geom_point(size=2)+
  geom_hline(yintercept =0,linetype = 2, size=1.2)+
  theme_bw()+ 
  labs(x="Fitted",y="Residuales")+
  theme(axis.title=element_text(size=18), 
        axis.text = element_text(size=16),
        legend.position = "none")

##efectos
ggcoef(m8,exclude_intercept=T,errorbar_height=.2, sort = "ascending")+
  geom_point(aes(size=10),col="red")+
  theme_classic()+
  theme(legend.position="none",
        axis.text=element_text(size=16),
        axis.title=element_text(size=18))


#Validación Cruzada #### SL- m2 y m6
library(caret)
set.seed(123)
train_control <- trainControl(method = "cv", number = 10)

modelo_gamma_m2 <- train(TW_sum ~ Diam_Holdfast + LT_stipes + Stipes, 
                         data = Morfo_Matrix, 
                         method = "glm", 
                         family = Gamma(link = "log"), 
                         trControl = train_control)

modelo_log_m6 <- train(log(TW_sum) ~ log(Diam_Holdfast) + log(LT_stipes), 
                       data = Morfo_Matrix, 
                       method = "lm", 
                       trControl = train_control)

print(modelo_gamma_m2)
print(modelo_log_m6)

#Validación Cruzada #### TL- m4 y m8

set.seed(123)
train_control <- trainControl(method = "cv", number = 10)

modelo_gamma_m4 <- train(TW_sum ~ Diam_Holdfast + LT, 
                         data = Morfo_Matrix, 
                         method = "glm", 
                         family = Gamma(link = "log"), 
                         trControl = train_control)

modelo_log_m8 <- train(log(TW_sum) ~ log(Diam_Holdfast) + log(LT), 
                       data = Morfo_Matrix, 
                       method = "lm", 
                       trControl = train_control)

print(modelo_gamma_m4)
print(modelo_log_m8)


##Diferencias entre sitios??

m8_site=lm( log(TW_sum) ~ log(Diam_Holdfast) + log(LT)+ Zone, data = Morfo_Matrix)
summary(m8_site)
anova(m8_site)

##TABLA CON RESUMEN DE MODELOS-----------------------------
resultados_modelos <- data.frame(
  Modelo = c("Gamma (m2)", "Log-Normal (m6)", "Gamma (m4)", "Log-Normal (m8)"),
  RMSE = c(3.305251, 0.6810842, 5.250369, 0.7079293),
  R2 = c(0.7374495, 0.8497032, 0.7621041, 0.8351893),
  MAE = c(1.667362, 0.5371123, 2.38629, 0.5312192)
)

resultados_modelos=flextable(resultados_modelos)
# Imprimir la tabla
library(officer)
library(flextable)
print(resultados_modelos)
results= read_docx()

results <- results %>%
  body_add_flextable(resultados_modelos)
print(results, target = "Table_S1.docx")##m6 y m8


##Diferencias entre zona y manejo--------------------------
# Predecir biomasa log-transformada usando m8
Morfo_Matrix$predicted_log_TW <- predict(m8, newdata = Morfo_Matrix)

# Transformar de vuelta a escala original
Morfo_Matrix$predicted_TW <- exp(Morfo_Matrix$predicted_log_TW)


# Ajustar un modelo con interacciones entre variables morfológicas y Zone + Management
m8_interaction <- lm(log(TW_sum) ~ log(Diam_Holdfast) + log(LT) + Zone + Management, 
                     data = Morfo_Matrix %>% filter(Diam_Holdfast < 40))

# Resumen del modelo
summary(m8_interaction)
anova(m8_interaction)

emmeans_zone <- emmeans(m8_interaction, pairwise ~ Zone)
emmeans_management <- emmeans(m8_interaction, pairwise ~ Management)


#plot visualizar diferencias
ggplot(Morfo_Matrix %>% filter(Diam_Holdfast < 40), aes(x = Diam_Holdfast, y = predicted_TW)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  facet_grid(Zone ~ Management) +
  labs(x = "Diámetro del Disco (cm)", y = "Biomasa estimada (g)", 
       title = "Biomasa Estimada por Zona y Tipo de Manejo") +
  theme_minimal()


##Proporción de la biomasa entre estructuras
prop_biom= Morfo_Matrix<- read.csv("Morfo_Matriz_trabeculata.csv", sep=";") %>% 
  mutate(Zone= case_when(Site=="Isla Grande de Atacama" | Site=="Puerto Viejo" ~ "North",
                         Site=="Chanaral TURF" | Site=="Chanaral OA" ~ "North-Central",
                         Site=="Los Molles" | Site=="La Ballena" ~ "Central"))
# Cargar la base de datos
# Asegúrate de que `prop_biom` ya esté cargado en tu entorno

# Calcular proporciones
prop_biom$prop_holdfast <- prop_biom$Weight_Holdfast / prop_biom$Total.Weight
prop_biom$prop_stipes <- prop_biom$Weight_stipes / prop_biom$Total.Weight
prop_biom$prop_blades <- prop_biom$Weight_blades / prop_biom$Total.Weight

# Calcular los promedios generales
mean_holdfast <- mean(prop_biom$prop_holdfast, na.rm = TRUE)
mean_stipes <- mean(prop_biom$prop_stipes, na.rm = TRUE)
mean_blades <- mean(prop_biom$prop_blades, na.rm = TRUE)

se_holdfast <- sd(prop_biom$prop_holdfast, na.rm = TRUE) / sqrt(sum(!is.na(prop_biom$prop_holdfast)))
se_stipes <- sd(prop_biom$prop_stipes, na.rm = TRUE) / sqrt(sum(!is.na(prop_biom$prop_stipes)))
se_blades <- sd(prop_biom$prop_blades, na.rm = TRUE) / sqrt(sum(!is.na(prop_biom$prop_blades)))


# Mostrar resultados
cat("Promedio de proporciones con errores estándar:\n")
cat("Holdfast: ", mean_holdfast, "±", se_holdfast, "\n")
cat("Stipes:   ", mean_stipes, "±", se_stipes, "\n")
cat("Blades:   ", mean_blades, "±", se_blades, "\n")
  
