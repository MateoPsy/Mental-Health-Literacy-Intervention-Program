# Simulated dataset for teacher mental health and student outcomes in a stepped wedge design ####

# replicability
set.seed(1234)

# Libraries ####

library(lme4)
library(lmerTest)
library(ggplot2)
library(dplyr)
library(tidyr)

# Dataset creation ####

## BASIC INPUTS ####

# Sample size
N <- 1032
n_classes <- 59

id <- 1:N
class_id <- rep(1:n_classes, length.out = N)
teacher_id <- class_id

groups <- c("control", "intervention", "delayed_intervention")
class_group <- sample(rep(groups, length.out = n_classes))
group <- class_group[class_id]


# AGE + SEX 

age_probs <- c("11"=0.30,"12"=0.40,"13"=0.19,"14"=0.11)
sex_probs <- c("boy"=0.38,"girl"=0.47,"not_specified"=0.15)

age <- sample(as.numeric(names(age_probs)), N, replace=TRUE, prob=age_probs)
sex <- sample(names(sex_probs), N, replace=TRUE, prob=sex_probs)


## HELPING FUNCTIONS ####

truncate_round <- function(x, min, max){
  x[x < min] <- min
  x[x > max] <- max
  round(x)
}

scale_teacher <- function(x){
  as.numeric(scale(x))
}


## Teacher scores (MHS) ####

teacher_df <- data.frame(
  teacher_id = 1:n_classes,
  group = class_group
)

# Strong stable teacher trait
sd_between <- 10     # between-teacher SD
sd_within  <- 4     # within-teacher fluctuation

teacher_random_intercept <- rnorm(n_classes, 0, sd_between)

# Baseline for ALL teachers
teacher_df$MHS_T1 <- truncate_round(
  23 + teacher_random_intercept + rnorm(n_classes, 0, sd_within),
  10, 50
)

### CONTROL GROUP ####
control_idx <- teacher_df$group == "control"

for(t in 2:4){
  teacher_df[[paste0("MHS_T",t)]][control_idx] <-
    truncate_round(
      23 + teacher_random_intercept[control_idx] +
        rnorm(sum(control_idx), 0, sd_within),
      10, 50
    )
}


### INTERVENTION GROUP (improves from T2) ####

int_idx <- teacher_df$group == "intervention"

teacher_df$MHS_T2[int_idx] <-
  truncate_round(
    rnorm(sum(int_idx),
          36 + teacher_random_intercept[int_idx] + 
          rnorm(sum(int_idx), 0, sd_within)),
    10, 50
  )

teacher_df$MHS_T3[int_idx] <-
  truncate_round(
    rnorm(sum(int_idx),
          36 + teacher_random_intercept[int_idx] + 
            rnorm(sum(int_idx), 0, sd_within)),
    10, 50
  )

teacher_df$MHS_T4[int_idx] <-
  truncate_round(
    rnorm(sum(int_idx),
          36 + teacher_random_intercept[int_idx] + 
            rnorm(sum(int_idx), 0, sd_within)),
    10, 50
  )

### DELAYED INTERVENTION (improves at T4) ####
del_idx <- teacher_df$group == "delayed_intervention"

# T2 & T3 like control
teacher_df$MHS_T2[del_idx] <-
  truncate_round(
    rnorm(sum(del_idx),
          23 + teacher_random_intercept[del_idx] + 
            rnorm(sum(int_idx), 0, sd_within)),
    10, 50
  )

teacher_df$MHS_T3[del_idx] <-
  truncate_round(
    rnorm(sum(del_idx),
          23 + teacher_random_intercept[del_idx] + 
            rnorm(sum(int_idx), 0, sd_within)),
    10, 50
  )

# T4 improves
teacher_df$MHS_T4[del_idx] <-
  truncate_round(
    rnorm(sum(del_idx),
          36 + teacher_random_intercept[del_idx] + 
            rnorm(sum(int_idx), 0, sd_within)),
    10, 50
  )

## Student scores (UMHLA) ####

dataset <- data.frame(
  id = id,
  class_id = class_id,
  teacher_id = teacher_id,
  group = group,
  age = age,
  sex = sex
)

dataset <- merge(dataset, teacher_df, by=c("teacher_id","group"))

# Baseline UMHLA (T1) for ALL students
dataset$UMHLA_T1 <- truncate_round(
  rnorm(N, 20, 9.3),
  8, 48
)

# Longitudinal UMHLA
dataset$UMHLA_T2 <- NA
dataset$UMHLA_T3 <- NA
dataset$UMHLA_T4 <- NA


### CONTROL GROUP ####

control_idx <- dataset$group == "control"

# T2 
teacher_scaled_T2 <- scale_teacher(dataset$MHS_T2[control_idx])
base_mult <- rnorm(sum(control_idx), 2, 0.9)
e <- rnorm(length(dataset$UMHLA_T1[control_idx])) # normal error term

dataset$UMHLA_T2[control_idx] <-
  truncate_round(
    dataset$UMHLA_T1[control_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T2) + 
      (.2 * base_mult * teacher_scaled_T2) + e, 
    8, 48)


# T3 
teacher_scaled_T3 <- scale_teacher(dataset$MHS_T3[control_idx])
base_mult <- rnorm(sum(control_idx), -1.5, 1)

e <- rnorm(length(dataset$UMHLA_T2[control_idx])) # normal error term

dataset$UMHLA_T3[control_idx] <-
  truncate_round(
    dataset$UMHLA_T2[control_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T3) + 
      (.2 * base_mult * teacher_scaled_T3) + e, 
    8, 48)



# T4
teacher_scaled_T4 <- scale_teacher(dataset$MHS_T4[control_idx])
base_mult <- rnorm(sum(control_idx), 3, 0.7)
e <- rnorm(length(dataset$UMHLA_T3[control_idx])) # normal error term

dataset$UMHLA_T4[control_idx] <-
  truncate_round(
    dataset$UMHLA_T3[control_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T4) + 
      (.2 * base_mult * teacher_scaled_T4) + e, 
    8, 48)



### INTERVENTION GROUP ####

int_idx <- dataset$group == "intervention"

# T2 (major moderated increase)
teacher_scaled_T2 <- scale_teacher(dataset$MHS_T2[int_idx])
base_mult <- rnorm(sum(int_idx), 12.65, 1.2)
e <- rnorm(length(dataset$UMHLA_T1[int_idx])) # normal error term

dataset$UMHLA_T2[int_idx] <-
  truncate_round(
    dataset$UMHLA_T1[int_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T2) + 
      (.2 * base_mult * teacher_scaled_T2) + e, 
    8, 48)



# T3 
teacher_scaled_T3 <- scale_teacher(dataset$MHS_T3[int_idx])
base_mult <- rnorm(sum(int_idx), -3.8, 1)
e <- rnorm(length(dataset$UMHLA_T3[int_idx])) # normal error term

dataset$UMHLA_T3[int_idx] <-
  truncate_round(
    dataset$UMHLA_T2[int_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T3) + 
      (.2 * base_mult * teacher_scaled_T3) + e, 
    8, 48)



# T4
teacher_scaled_T4 <- scale_teacher(dataset$MHS_T4[int_idx])
base_mult <- rnorm(sum(int_idx), 2, 0.7)
e <- rnorm(length(dataset$UMHLA_T3[int_idx])) # normal error term

dataset$UMHLA_T4[int_idx] <-
  truncate_round(
    dataset$UMHLA_T3[int_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T4) + 
      (.2 * base_mult * teacher_scaled_T4) + e, 
    8, 48)


### DELAYED INTERVENTION GROUP ####

del_idx <- dataset$group == "delayed_intervention"


# T2 
teacher_scaled_T2 <- scale_teacher(dataset$MHS_T2[del_idx])
base_mult <- rnorm(sum(del_idx), 1, 0.7)
e <- rnorm(length(dataset$UMHLA_T2[del_idx])) # normal error term

dataset$UMHLA_T2[del_idx] <-
  truncate_round(
    dataset$UMHLA_T1[del_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T2) + 
      (.2 * base_mult * teacher_scaled_T2) + e, 
    8, 48)


# T3 
teacher_scaled_T3 <- scale_teacher(dataset$MHS_T3[del_idx])
base_mult <- rnorm(sum(del_idx), -2, 0.7)
e <- rnorm(length(dataset$UMHLA_T3[del_idx])) # normal error term

dataset$UMHLA_T3[del_idx] <-
  truncate_round(
    dataset$UMHLA_T2[del_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T3) + 
      (.2 * base_mult * teacher_scaled_T3) + e, 
    8, 48)



# T4 (major moderated jump)
teacher_scaled_T4 <- scale_teacher(dataset$MHS_T4[del_idx])
base_mult <- rnorm(sum(del_idx), 15.12, 2)
e <- rnorm(length(dataset$UMHLA_T4[del_idx])) # normal error term

dataset$UMHLA_T4[del_idx] <-
  truncate_round(
    dataset$UMHLA_T3[del_idx] + 
      (1*base_mult) + 
      (.04*teacher_scaled_T4) + 
      (.2 * base_mult * teacher_scaled_T4) + e, 
    8, 48)



# Long format dataset ####

long_data <- dataset %>%
  pivot_longer(
    cols = c(starts_with("UMHLA_T"), starts_with("MHS_T")),
    names_to = c(".value", "time"),
    names_pattern = "(UMHLA|MHS)_T(\\d)"
  )

# Create numeric time variable
long_data$time_num <- as.numeric(gsub("UMHLA_T", "", long_data$time))


# Intervention dummy (1 = intervention, 0 = control)
long_data$intervention_timevarying <- 0

# Immediate intervention (active from T2)
long_data$intervention_timevarying[
  long_data$group == "intervention" &
    long_data$time >= 2
] <- 1

# Delayed intervention (active from T4)
long_data$intervention_timevarying[
  long_data$group == "delayed_intervention" &
    long_data$time >= 4
] <- 1

long_data <- as.data.frame(long_data)




# write to csv
write.csv(dataset, file = "wide_dataset.csv", row.names = FALSE)
write.csv(long_data, file = "long_dataset.csv", row.names = FALSE)

message("Simulation complete. Files saved: wide_dataset.csv, long_dataset.csv")
