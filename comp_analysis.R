library(ggplot2)
library(tidyr)
library(dplyr)
library(ggpmisc)
library(ggpubr)
library(car)
library(survival)
library(survminer)
library(patchwork)
library(ggstats)
library(coxme)
library(ggpubr)
library(patchwork)
library(glmmTMB)

source("/Users/monicadonegan/Downloads/Reciprocal_Manuscript/CompetitionAssay/load_datasets.R")

## quick plots of primer testing 
## add to supplementals 
curve %>% 
ggplot(aes(average_CT, log10CFU_per_g)) +
  geom_point() +
  stat_smooth(method = "lm", se = FALSE) +
 stat_regline_equation(label.x.npc = 'left', label.y.npc = 'bottom') + 
  xlim(14,36) +
  ylim(4, 10) +
 # stat_correlation() + 
  theme_bw() + facet_wrap(~machine)


ggplot(primers, aes(log, test_CT, color = primer)) +
  geom_point() +
  scale_color_manual(values = c("slateblue2", 'black', "tomato1") ) + 
  facet_wrap(~test, ncol = 1) + 
  ylab('CT value') +
  stat_smooth(method = "lm", se = FALSE) +
  stat_regline_equation(label.x.npc = 'middle', label.y.npc = 'top') + 
  ylim(15, 30) +
 theme_bw() + 
  theme(legend.position = 'top')

ratio<- 
  primer_ratio %>% 
  filter(Sample %in% c("Je115-cell", "Je115-plant" ,"D06-cell")) %>%
  ggplot(aes(primer, ct, fill = primer)) + 
  geom_col(position = 'dodge') +
  facet_wrap(~Sample, ncol = 3) +
    geom_hline(yintercept = 37, linetype = 'dashed') + 
  scale_fill_manual(values = c("slateblue2", 'black', "tomato1") ) + 
 # coord_flip() +
  ylab('CT value') +
  theme_bw() + 
  theme(legend.position = 'none') +
  labs(tag = 'A')

primer_inoc %>% 
  filter(measure == 'ratio') %>%
  ggplot(aes(Strain, ct, fill = Strain)) + 
  geom_col(position = 'dodge') +
  geom_text(aes(label = round(ct,2), hjust = 0.4)) + 
  facet_wrap(~year, scales = 'free') + 
  scale_fill_manual(values = c("slateblue2","tomato1",  '#FCFDBFFF') ) + 
  xlab('Inoculum') +
  ylab('traK / mdtA CT ratio') +
  theme_bw() + 
  theme(legend.position = 'none') 

## in planta 

plant_test<- test_primers %>%
  mutate(Strain = case_when(
    Strain == 'D06'~ 'D06-plant', 
    TRUE~ 'Je115-plant'
  ), Primer = case_when(
    Primer == 'dox'~ 'mdtA', 
    TRUE ~ 'traK'
  )) %>%
  ggplot(aes(Primer, mean)) + 
  geom_boxplot() + 
  geom_jitter() +
  ylab('CT value') +
  facet_wrap(~Strain) + 
  geom_hline(yintercept = 37, linetype = 'dashed') + 
  theme_bw()+ 
  labs(tag = 'B')

ratio / plant_test

## overwinter 
ow_plot<- ow_all %>% 
  filter(Recovery != 'never') %>%
  ggplot(aes(Strain, fill = as.factor(Recovery)))+
  geom_bar() + 
  ylab("Count of Vines") + 
  scale_fill_manual(values = c('red', 'slategray'))+ 
  facet_wrap(~year, ncol = 1) +
  theme_bw() + 
  theme(legend.position = 'none')

ow_plot

model_ow<- glm(as.numeric(Recovery)~ Strain * as.factor(year) + log_max.x, 
               family = 'binomial', data = ow_all_filt)
summary(model_ow)
Anova(model_ow)

## move Root to left side of 0
mv_a<- movement %>%
  filter(year == '2023') %>%
  mutate(Distance = factor(Distance, levels = rev(c('R', '0', '30', '60')))) %>%
  filter(pos_any == 1) %>%
  ggplot(aes(Strain, pos_any / n)) +
  geom_col() + 
  facet_grid(Distance~ month ) + 
  theme_bw() + 
  labs(tag = 'A')

mv_b <- movement %>%
  filter(year == '2024') %>%
  mutate(Distance = factor(Distance, levels = rev(c('R', '0', '30', '60')))) %>%
  filter(pos_any == 1) %>%
  ggplot(aes(Strain, pos_any / n)) +
  geom_col() + 
  facet_grid(Distance~ month ) + 
  theme_bw() + 
  labs(tag = 'B')

mv_a + mv_b 

## model of movement at 0, 30, 60 in positive plants 
# excludes plants that never were pos
model_movement <- glmmTMB(pos_any ~  Strain + Distance + month + (1 | year),
                          family = 'binomial', data = movement_filt_pos)
summary(model_movement)
Anova(model_movement)


## part 1 - stem testing both months up vine
mixed_stem<-summary_pivot_group %>% 
  filter(Strain == 'Mix', Type == 'stem') %>%
  mutate(Distance = factor(Distance, levels = c('60', '30', '0')), cohort = factor(cohort, levels = c('4week', '12week'))) %>%
  ggplot(aes(cohort, pos/ n.y, fill = winner)) + 
  geom_col( ) + 
  scale_fill_manual(values = c("slateblue2", "tomato1", '#FCFDBFFF') ) + 
  facet_grid(Distance~year) +
  theme_bw() + 
  labs(tag = 'A')

## part 2 - petiole testing in both cohorts at 0

mixed_petioles<- summary_pivot_group_cohort %>% 
  filter(Strain == 'Mix', month == '09', Type == 'petiole', Distance== 0) %>%
  mutate(Type = factor(Type, levels = c('stem', 'petiole'))) %>%
  ggplot(aes(cohort, pos , fill = winner)) + 
  geom_col( ) + 
  xlab('Cohort') +
  scale_fill_manual(values = c("slateblue2", "tomato1", '#FCFDBFFF') ) + 
    facet_grid(Distance~year) +
  theme_bw() + 
  labs(tag = 'B')

layout <- '
AA
AA
AA
BB'

mixed_stem + mixed_petioles + plot_layout(design = layout)

## fisher exact tests
mixed_infections_st <- mixed_infections %>%
  filter(
    Type == 'stem', year == 2024) 
mix_inf_st<- table(mixed_infections_st$Distance, mixed_infections_st$winner )

fet_stem <- fisher.test(mix_inf_st)
print(fet_stem)

mixed_infections_all <- mixed_infections %>%
  filter(Distance== 0, year ==2024, month == '09') 

mix_inf_both<- table(mixed_infections_all$winner, mixed_infections_all$Type)

fet_both <- fisher.test(mix_inf_both)
print(fet_both)

## mixed inoc after the winter

mixed_infections %>% 
  filter(Strain == 'Mix', month != '09', Type == 'petiole') %>%
  ggplot(aes(Experiment , fill = winner)) + 
  geom_bar( ) + 
  xlab('Cohort') +
  scale_fill_manual(values = c( "tomato1", '#FCFDBFFF') ) + 
  theme_bw() 

### symptoms before and after winter 

survival_fit<- survfit(Surv(days, as.numeric(scorch2)) ~  Strain , data = prewinter)

## scorch 
prewinter_graph<- ggsurvplot(survival_fit, palette = c("slateblue2", "tomato1", 'yellow4'),
           ylab = "Scorch", conf.int = T) 

mod_cox<- coxme(Surv(days, as.numeric(scorch2)) ~ Strain + (1 | year) , data = prewinter)
Anova(mod_cox, type = "III")

## post winter 
survival_fit<- survfit(Surv(days, as.numeric(scorch2)) ~  Strain , data = postwinter)

## scorch 
postwinter_graph <- ggsurvplot(survival_fit, palette = c("slateblue2", "tomato1", 'yellow4'),
           ylab = "Scorch", conf.int = T) 

mod_cox_post<- coxme(Surv(days, as.numeric(scorch2)) ~ Strain + (1 |year), data = postwinter)
Anova(mod_cox_post, type = "III")

prewinter_graph$plot / postwinter_graph$plot

