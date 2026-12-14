source("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/comp_processing.R")
library(tidyr)
library(dplyr)

curve<- read.csv("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/standard_curve.csv")

primers<- read.csv("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/primer_efficiency.csv")

primer_ratio<- read.csv("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/primer_ratio.csv")

primer_inoc<- read.csv("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/primer_inoculum.csv")

## summer 2023 
setwd("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/2023-2024")

## 2024 data
all_data_23_24<- input_qpcr_files("rt23_24_testing_setup.csv", "rt23_24_testing") %>% 
  filter(Experiment %in% c("Comp", "Comp2425")) %>% 
  group_by(Sample.Name,Sample.Date, Strain, Replicate, Run.Date, Experiment, Distance, Type) %>%
  summarise(mean = mean(Ct), n=n(), sd = sd(Ct)) 

summary_24<- determine_positives(all_data_23_24, 37) 
summary_24<- summary_24 %>% select(! c(Experiment)) %>% 
  mutate(Replicate = as.integer(Replicate), Primer = 'recF1', 
         Distance = as.character(Distance))

summary_24<- summary_24[,-2] ## remove Sample.Name 

## 2023 data 
data_2023<- read.csv("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/compassay_2023_3.csv") %>% 
  group_by(Sample.Date, Strain, Replicate, Type, Distance, Primer) %>%
  summarise(mean = mean(ct), n=n(), sd = sd(ct)) %>%
  mutate(Experiment = "Comp", Distance = as.character(Distance))

data_2023<- determine_positives(data_2023, 37)
data_2023$Run.Date<- as.Date(data_2023$Sample.Date, format="%m/%d/%y")

## 2024 dox tra data
## 2025 data
data_2024<- read.csv("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/comp_2024_data.csv") %>% 
  group_by(Experiment, Run.Date, Sample.Date, Strain, Replicate, Distance, Type,Primer) %>%
  summarise(mean = mean(ct), n=n(), sd = sd(ct)) %>% 
  mutate(Distance = as.character(Distance))

data_2024<- determine_positives(data_2024, 37)
data_2024$Run.Date<- as.Date(data_2024$Run.Date, format="%m/%d/%y")

## 2025 data
data_2025<- read.csv("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles/comp_2025_data.csv") %>% 
  group_by(Experiment, Run.Date, Sample.Date, Strain, Replicate, Distance, Type,Primer) %>%
  summarise(mean = mean(ct), n=n(), sd = sd(ct)) %>% 
  mutate(Distance = as.character(Distance))

data_2025<- determine_positives_25(data_2025, 32)
data_2025$Run.Date<- as.Date(data_2025$Run.Date, format="%m/%d/%y")

allyears<- rbind(data_2023, summary_24, data_2024,data_2025) 

## check numbers for overwinter 
vines_2023<- sum_by_vine_comp(allyears, 2023, 'Comp') 
vines_2024_a<- sum_by_vine_comp(allyears, 2024, 'Comp')
comp_oc_a<- overwinter_curing(vines_2023, vines_2024_a) %>% filter(Recovery != 'never')  %>% mutate(year = 2023, chill_hours = 1498)

vines_2024<- sum_by_vine_comp(allyears, 2024, 'Comp2425') 
vines_2025<- sum_by_vine_comp(allyears, 2025, 'Comp2425')
comp_oc<- overwinter_curing(vines_2024, vines_2025) %>% filter(Recovery != 'never')  %>% mutate(year = 2024, chill_hours = 1778) 

ow_all<- rbind(comp_oc, comp_oc_a) 

ow_all_filt<- rbind(comp_oc, comp_oc_a) %>% filter(log_max.x >0) 


## group by dist
movement<- allyears %>% 
  filter(! Type == 'petiole') %>% 
  group_by(Distance, Strain, Replicate, Experiment, month, year) %>%
  summarize(sum = sum(Response), pos_any = ifelse(sum > 0, 1, 0))

movement_sum <- movement %>%
  filter(pos_any == 1) %>%
  group_by(Strain, Replicate, Experiment, month, year) %>% 
  summarize(n=n(), pos = ifelse(sum(pos_any) > 0, 1, 0)) %>%
  group_by(Strain, Experiment, month, year) %>%
  summarize(n= n())

movement <- merge(movement, movement_sum, by = c("Strain", "Experiment", "month", "year"))

## group without distance to filter never pos plants
movement_sum_nodist <- movement %>%
  group_by(Strain, Replicate, Experiment, month, year) %>% 
  summarize(n=n(), pos = ifelse(sum(pos_any) > 0, 1, 0)) 

movement_filt_pos <- merge(movement, movement_sum_nodist, by = c('Strain', 'Replicate', 'Experiment', 'month', 'year'))  %>% filter(pos==1, Distance != 'R')

## mapping the winner in mixed inf 
mixed_infections <- allyears %>%
  filter(Primer != 'recF1', Strain == 'Mix', Response == 1) %>% 
  group_by(Experiment, Type, Strain, Replicate, month, year, Distance) %>%
  mutate(pos = sum(Response), winner = ifelse(pos == 2, 'mix', 'single'))  %>% ungroup() %>%
  mutate(winner = case_when(
    winner == 'single' & Primer == 'tra' ~ 'Je115', 
    winner == 'single' & Primer == 'dox' ~ 'D06', 
    TRUE ~ winner
  )) %>% 
  group_by(Experiment, Type, Strain, Replicate, month, year, Distance, winner) %>% 
  summarize(n=n())



summary_pivot_group<- merge(mixed_infections, allyears, by = c("Type", "Strain", "Replicate", 'month', 'year', "Distance", "Experiment"), all.y = T) %>% 
  mutate(winner = case_when(
    Strain != 'Mix' ~ Strain, 
    TRUE ~ winner
  )) %>% 
  filter(Response == 1, ! is.na(winner)) %>%
  group_by(Experiment, Type, Strain, Replicate, month, year, Distance, winner) %>%  summarize(pos = ifelse(sum(Response) >0, 1, 0), n=n())


summary_pivot_group_stem <- summary_pivot_group %>% 
  filter(Type ==  'stem') %>%
  group_by(Experiment, Strain, Replicate, month, year) %>% 
  summarize(n_stem=n()) %>%
  mutate(cohort = case_when(
    month == '09' ~ '12week',
    TRUE~ '4week', 
  ) )

summary_pivot_group_cohort <- merge(summary_pivot_group, summary_pivot_group_stem, by = c("Experiment", "Strain", "Replicate", "month", "year"), all.x = T) %>% 
  mutate(cohort = ifelse(is.na(cohort), "field", cohort))
  

## movement_sum 
summary_pivot_group <- merge(summary_pivot_group_cohort, movement_sum, by = c("Strain", "month", "year", "Experiment"))

## rebind ow_fil
ow_all_filt_merge<- merge(ow_all_filt, mixed_infections, by = c("Strain", "Replicate", 'year'), all.x = T) %>% 
  mutate(winner = ifelse(is.na(winner), Strain, winner))

## symptoms

setwd("/Users/monicadonegan/Documents/GitHub/Competitive_Exclusion/datafiles")
symptom_23<- read.csv("compassay_symptoms_2023_2024.csv")
symptom_24<- read.csv("compassay_symptoms_2024_2025.csv")

symptom_23_long<- symptom_23 %>%
  pivot_longer(cols = starts_with("X"), names_to= "Date", values_to= "Scorch") %>%
  mutate(Date = str_replace(Date, "X", "")) %>%
  mutate(Date = format(as.Date(Date, format = "%m.%d.%y")), 
         year = format(as.Date(Date, format="%Y-%M-%d"),"%Y"))

symptom_24_long<- symptom_24 %>%
  pivot_longer(cols = starts_with("X"), names_to= "Date", values_to= "Scorch") %>%
  mutate(Date = str_replace(Date, "X", "")) %>%
  mutate(Date = format(as.Date(Date, format = "%m.%d.%y")), 
         year = format(as.Date(Date, format="%Y-%M-%d"),"%Y"))

## add positives
symptom_23_long_2023<- merge(symptom_23_long, vines_2023, by = c("Strain", "Replicate")) %>% filter(pos_any ==1, year == '2023' ) %>% symptom_join_for_surv('6/22/23', '2023-09-20')

symptom_23_long_2024<- merge(symptom_23_long, vines_2024_a, by = c("Strain", "Replicate")) %>% filter(pos_any ==1, year == '2024') %>% symptom_join_for_surv('4/23/24', '2024-08-06')

symptom_24_long_2024<- merge(symptom_24_long, vines_2024, by = c("Strain", "Replicate")) %>% filter(pos_any ==1, year == '2024') %>% symptom_join_for_surv('7/2/24', '2024-09-19') %>% mutate(scorch2 = as.numeric(scorch2))

symptom_24_long_2025<- merge(symptom_24_long, vines_2025, by = c("Strain", "Replicate")) %>% filter(pos_any ==1 , year == '2025') %>% symptom_join_for_surv('4/22/25', '2025-07-31') %>%
  mutate(scorch2 = as.numeric(scorch2))

## pre winter 
prewinter<- rbind(symptom_24_long_2024, symptom_23_long_2023) %>% mutate(year = format(as.Date(date, format="%Y-%M-%d"),"%Y"))

## post winter
postwinter<- rbind(symptom_24_long_2025, symptom_23_long_2024) %>% mutate(year = format(as.Date(date, format="%Y-%M-%d"),"%Y"))

test_primers<- allyears %>% filter(Primer!= 'recF1', Strain != 'Mix')

test_primers_sum<- test_primers %>% 
  group_by(Sample.Date, Strain, Replicate, Type, Distance, Experiment, year, month) %>% 
  summarize(pos = ifelse(sum(Response) > 0, 1, 0)) 

test_primers <- merge(test_primers, test_primers_sum, by =c("Sample.Date", "Strain", "Replicate", "Type", "Distance", "Experiment", "year", "month"), all.x =T) %>% filter(pos ==1)

test_primers %>%
  ggplot(aes(Primer, mean)) + 
  geom_boxplot() + 
  geom_jitter() +
  facet_wrap(~Strain)

log<- allyears %>% 
  filter(Response > 0) %>% 
  group_by(Sample.Date, Strain, Type, Distance, Replicate, Experiment, month) %>%
  summarize(log_max = max(log))


