library(dplyr)
library(stringr)
library(tidyverse)

input_qpcr_files<- function(setup_path, raw_data_path){
  qpcr_setup<- read.csv(setup_path)
  qpcr_setup$Run.Date<- as.Date(qpcr_setup$Run.Date, format="%m/%d/%y")
  setwd(raw_data_path)
  list<- list.files()
  outputs<- c()
  for (i in 1:length(list)) {
    print(i)
    name <- list[i]
    name<- str_remove(name, '.csv')
    print(name)
    
    plate<- read.csv(list[i])
    datestring<- as.POSIXct(str_split(name, "_")[[1]][3],format="%m-%d-%y") ## change to 3 index 
    
    if (plate[28,1] == 'Well') {
      colnames(plate)<- plate[28,]
      plate<- plate[29:124,]
      
    } else if (plate[29,1] == 'Well') {
      colnames(plate)<- plate[29,]
      plate<- plate[30:125,]
    }
    colnames(plate)[2]<- 'Sample.Name'
    plate$Run.Date<- as.Date(datestring)
    plate$Ct[plate$Ct == 'Undetermined'] <- 40
    plate$Ct <- as.numeric(plate$Ct)
    name<- str_split(name, "_")[[1]][2]
    assign(name, plate)
    outputs<- c(outputs, plate)
  }
  rm(plate)
  local_env<- environment()
  Pattern1<-grep("plate",names(local_env),value=TRUE)
  Pattern1_list<-do.call("list",mget(Pattern1))
  all_data<- bind_rows(Pattern1_list, .id = "column_label")
  print('last line')
  print(colnames(qpcr_setup))
  all_data2<- merge(all_data, qpcr_setup, by=c('Run.Date', 'Sample.Name'))
  return(all_data2)
}

determine_positives<- function(summary, ct_cutoff){ 
  summary$CFUperG <- (summary$mean * -0.245 + 12.8) 
  ### add an infected column 
  summary$Status<- ''
  summary$Response <- 0
  for (i in 1:dim(summary)[1]) {
    if (summary$mean[i] < ct_cutoff ) {
      summary$Status[i]<- 'Xf+'
      summary$Response[i]<- 1
    } else {
      summary$Status[i]<- '(-)'
    }
  }
  
  summary$log <- (summary$CFUperG)
  summary$log[summary$Status != 'Xf+'] <- 0 
  
  summary$year<- format(as.Date(summary$Sample.Date, format="%m/%d/%y"),"%Y")
  summary$month<- format(as.Date(summary$Sample.Date, format="%m/%d/%y"),"%m")
  return(summary)
}

determine_positives_25<- function(summary, ct_cutoff){ 
  summary$CFUperG <- (summary$mean * -0.314  + 14)
  ### add an infected column 
  summary$Status<- ''
  summary$Response <- 0
  for (i in 1:dim(summary)[1]) {
    if (summary$mean[i] < ct_cutoff ) {
      summary$Status[i]<- 'Xf+'
      summary$Response[i]<- 1
    } else {
      summary$Status[i]<- '(-)'
    }
  }
  
  summary$log <- (summary$CFUperG)
  summary$log[summary$Status != 'Xf+'] <- 0 
  
  summary$year<- format(as.Date(summary$Sample.Date, format="%m/%d/%y"),"%Y")
  summary$month<- format(as.Date(summary$Sample.Date, format="%m/%d/%y"),"%m")
  return(summary)
}

sum_by_vine_comp<- function(df, year_filter, exp) {
  new_sum<- df %>%
    dplyr::filter(year == year_filter, Experiment == exp) %>%
    group_by(Strain, Replicate) %>%
    summarise(pos_tot = sum(Response), n = n(), log_max = max(log)) %>%
    mutate(pos_any = ifelse(pos_tot >0 , 1, 0))
  return(new_sum)
}

overwinter_curing<- function(df1, df2) {
  overwinter<- merge(df1, df2, by = c('Strain', 'Replicate'), all.y = T)
  
  overwinter$Recovery <- overwinter$pos_any.x - overwinter$pos_any.y
  overwinter$Recovery<- ifelse(overwinter$pos_any.x == 0 & overwinter$pos_any.y == 0, 'never', overwinter$Recovery)
  overwinter$Recovery[overwinter$Recovery== -1]<- 0
  return(overwinter)
}

symptom_join_for_surv<- function(df, min_date, max_date) {
  symptom_join <- df %>%
    group_by(Strain, Replicate, Scorch, pos_any) %>%
    summarize(earliest_scorch = min(Date)) %>% 
    group_by(Strain, Replicate, pos_any) %>% 
    summarize(scorch2 = max(Scorch), date = max(earliest_scorch)) %>%
    mutate(date = ifelse(scorch2 == 0, max_date, date))
  print('here')
  symptom <- symptom_join %>% 
    mutate(days = as.Date(date) - as.Date(min_date, format="%m/%d/%y")) %>% 
    filter(pos_any ==1) 
  return(symptom)
}

process_symptom_by_type<- function(df_csv, sum_byvine_df, bk_date, hop_date, end_date) {
  symptom_file<- read.csv(df_csv)
  symptom_join<- merge(symptom_file, sum_byvine_df, by = c("Cluster", "Strain", "Replicate", "Location", "Variety"), all.x = T)
  symptom_long<- symptom_join %>%
    pivot_longer(cols = starts_with("X"), names_to= "date", values_to= "Scorch") %>%
    mutate(date = str_replace(date, "X", "")) %>%
    mutate(date = format(as.Date(date, format = "%m.%d.%y"))) %>% 
    filter(pos_any  == 1)
  symptom_long_bk<- symptom_join_for_surv(symptom_long[symptom_long$Location == 'Bakersfield',], bk_date, end_date) 
  print('symptom file is good')
  symptom_long_hop<- symptom_join_for_surv(symptom_long[symptom_long$Location == 'Hopland',], hop_date, end_date) 
  symptom_long<- rbind(symptom_long_bk, symptom_long_hop)
  return(symptom_long)
}

