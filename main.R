### r-library ###
# Mathematics Library
library("deSolve")

# Plot Library
library(ggplot2)
library(tidyr)
library(dplyr)

### r-variable} ###
## Variables
beta = 0.256 # contact rate
r = 0.143 # recover rate

parameters <- list(b = beta, r = r)
R0 = beta / r

N = 500 # Population
s = 100 # One Year outbreak

initial_conditions <- c(S = N - 1, I = 1, R = 0)
timepoints <- seq(0, s, 0.1)

### r-deterministic-sir ###
## SIR Model and Simulation
# Sets of ODE
SIR.ODE <- function(t, x, parameters) {
  with(as.list(c(parameters, x)), {
    dS <- -beta * S * I
    dI <- +beta * S * I - r * I
    dR <- r * I
    der <- c(dS, dI, dR)
    return(list(der))
  })
}

# Simulate by solve ODE
sir_ode_simulation <- as.data.frame(
  lsoda(
    y = initial_conditions,
    times = timepoints,
    func = SIR.ODE,
    parms = parameters
  )
)

### r-deterministic-sir-plot ###
sir_ode_long <- pivot_longer(
  sir_ode_simulation,
  cols = c(S, I, R),
  names_to = "Compartment",
  values_to = "Population"
)

ggplot(sir_ode_long, aes(x = time, y = Population, color = Compartment)) +
  geom_line(linewidth = 1) +
  labs(
    title = "SIR Model Simulation",
    x = "Time",
    y = "Population",
    color = "Compartment"
  ) +
  theme_minimal()

### r-stochastic-sir ###
SIR.stoch <- function(parms = c(b = beta, r = r),
                      initial = c(b = beta, r = r),
                      time.window = c(0, s)) {
  
  ## Initialise state and time
  state <- initial
  time <- time.window[1]
  
  ## Initial output
  output <- data.frame(
    t = time,
    S = state["S"],
    I = state["I"],
    R = state["R"]
  )
  
  ## Define state changes for infection and recovery
  processes <- matrix(
    0, nrow = 2, ncol = 3,
    dimnames = list(
      c("infection", "recovery"),
      c("S", "I", "R")
    )
  )
  
  processes["infection", ] <- c(-1, 1, 0) # infection happens
  processes["recovery", ]  <- c(0, -1, 1) # recovery happens
  
  ## Define propensities (i.e., the arrows from S -> I -> R => 2 probs)
  probabilities <- function(state) {
    S <- state["S"]
    I <- state["I"]
    
    c(
      infection = parms["b"] * S * I,
      recovery  = parms["r"] * I
    )
  }
  
  ## Gillespie algorithm (O(s)...?)
  # stop when outside time-frame or outbreak stills happen
  while (time < time.window[2] && state["I"] > 0) {
    
    # Calculate event propensities
    p <- probabilities(state)
    
    # Total propensity
    p.total <- sum(p)
    
    if (p.total <= 0) break
    
    # Generate waiting time (check ?rexp for manual + wiki info)
    tau <- rexp(1, rate = p.total)
    
    # Update time
    time <- time + tau
    
    # Stop if the next event exceeds the simulation window
    if (time > time.window[2]) break
    
    # Select event
    process_index <- sample(
      seq_along(p),
      size = 1,
      prob = p / p.total
    )
    
    # Update state
    state <- state + processes[process_index, ]
    
    # Record state
    output <- rbind(output, data.frame(
      t = time,
      S = state["S"],
      I = state["I"],
      R = state["R"]
    ))
  }
  
  return(output)
}

### r-stochastic-sir-plot ###
set.seed(123)

SIR.stoch_sim <- SIR.stoch(
  parms = unlist(parameters),
  initial = initial_conditions,
  time.window = c(0, s)
)

SIR.stoch_sim_long <- pivot_longer(
  SIR.stoch_sim,
  cols = c(S, I, R),
  names_to = "Compartment",
  values_to = "Population"
)

ggplot(SIR.stoch_sim_long, aes(x = t, y = Population, color = Compartment)) +
  geom_step(linewidth = 1) +
  labs(
    title = "Stochastic SIR Model",
    x = "Time",
    y = "Population",
    color = "Compartment"
  ) +
  theme_minimal()

### r-dual-simulation ###

library(ggplot2)
library(dplyr)
library(tidyr)
library(deSolve)

set.seed(123)

# Experiment settings

R0_values <- c(0.8, 1.0, 1.5, 2.0, 3.0, 5.0)

n_sim <- 33

timepoints_long <- seq(0, s, by = 1)


# Initial conditions and parameters

S0 <- as.numeric(initial_conditions["S"])
I0 <- as.numeric(initial_conditions["I"])
R_initial <- as.numeric(initial_conditions["R"])

initial <- c(S = S0, I = I0, R = R_initial)

# Fix recovery rate
r_rate <- 0.143

# Calculate beta for each R0
parameter_table <- data.frame(
  R0 = R0_values,
  beta = R0_values * r_rate / S0,
  r = rep(r_rate, length(R0_values))
)

print(parameter_table)

# Run deterministic and stochastic models

stoch_list <- list()
ode_list <- list()

for (j in seq_along(R0_values)) {
  
  R0_target <- R0_values[j]
  
  beta_new <- parameter_table$beta[j]
  r_new <- parameter_table$r[j]
  
  # Parameters for each model
  ode_parameters <- c(
    beta = beta_new,
    r = r_new
  )
  
  stoch_parameters <- c(
    b = beta_new,
    r = r_new
  )
  
  # Deterministic ODE
  ode_sim <- as.data.frame(
    lsoda(
      y = initial,
      times = timepoints_long,
      func = SIR.ODE,
      parms = ode_parameters
    )
  )
  
  ode_sim$R0 <- as.character(R0_target)
  
  ode_list[[j]] <- ode_sim
  
  # 33 stochastic trajectories
  for (i in 1:n_sim) {
    
    sim <- SIR.stoch(
      parms = stoch_parameters,
      initial = initial,
      time.window = c(0, s)
    )
    
    sim$simulation <- i
    sim$R0 <- as.character(R0_target)
    
    stoch_list[[paste(j, i, sep = "_")]] <- sim
  }
}

# Combine results
stoch_all <- bind_rows(stoch_list)
ode_all <- bind_rows(ode_list)

# Check results

print(parameter_table)

print(head(stoch_all))
print(head(ode_all))


### r-trajectory-plot ###

# Stochastic data
stoch_long <- stoch_all %>%
  pivot_longer(
    cols = c(S, I, R),
    names_to = "Compartment",
    values_to = "Population"
  )

# Deterministic data
ode_long <- ode_all %>%
  pivot_longer(
    cols = c(S, I, R),
    names_to = "Compartment",
    values_to = "Population"
  )

for (R0_target in R0_values) {
  
  current_stoch <- stoch_long %>%
    filter(R0 == as.character(R0_target))
  
  current_ode <- ode_long %>%
    filter(R0 == as.character(R0_target))
  
  p <- ggplot() +
    
    # Stochastic trajectories
    geom_step(
      data = current_stoch,
      aes(
        x = t,
        y = Population,
        colour = Compartment,
        group = interaction(simulation, Compartment)
      ),
      alpha = 0.65,
      linetype = "dashed"
    ) +
    
    # Deterministic trajectories
    geom_line(
      data = current_ode,
      aes(
        x = time,
        y = Population,
        group = Compartment
      ),
      colour = "black",
      linewidth = 1.2
    ) +
    
    labs(
      title = paste("SIR Model: R0 =", R0_target),
      subtitle = "33 stochastic trajectories vs deterministic ODE",
      x = "Time",
      y = "Population",
      colour = "Stochastic compartment"
    ) +
    
    theme_minimal() +
    theme(
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )
  
  print(p)
}

### r-stochastic-final-outbreak ###
n_hist <- 100

outbreak_list <- list()

for (j in seq_along(R0_values)) {
  
  R0_target <- R0_values[j]
  
  stoch_parameters <- c(
    b = parameter_table$beta[j],
    r = parameter_table$r[j]
  )
  
  outbreak_sizes <- numeric(n_hist)
  
  for (i in 1:n_hist) {
    
    sim <- SIR.stoch(
      parms = stoch_parameters,
      initial = initial,
      time.window = c(0, 1e6)
    )
    
    outbreak_sizes[i] <- as.numeric(
      initial["S"] - tail(sim$S, 1)
    )
  }
  
  outbreak_list[[j]] <- data.frame(
    R0 = as.character(R0_target),
    OutbreakSize = outbreak_sizes
  )
}

outbreak_data <- bind_rows(outbreak_list)

### r-deterministic-final-outbreak ###
final_size_prediction <- data.frame(
  R0 = as.character(R0_values),
  PredictedSize = NA_real_
)

for (j in seq_along(R0_values)) {
  
  beta_new <- parameter_table$beta[j]
  r_new <- parameter_table$r[j]
  
  final_equation <- function(S_inf) {
    log(S_inf / S0) +
      (beta_new / r_new) * (S0 + I0 - S_inf)
  }
  
  S_inf <- uniroot(
    final_equation,
    interval = c(1e-8, S0)
  )$root
  
  final_size_prediction$PredictedSize[j] <- S0 - S_inf
}

print(final_size_prediction)

### r-final-outbreak-plot ###
for (R0_target in R0_values) {
  
  current_data <- outbreak_data %>%
    filter(R0 == as.character(R0_target))
  
  current_prediction <- final_size_prediction %>%
    filter(R0 == as.character(R0_target))
  
  p <- ggplot(current_data, aes(x = OutbreakSize)) +
    
    geom_histogram(
      binwidth = 2,
      boundary = 0,
      fill = "skyblue",
      colour = "black"
    ) +
    
    {
      if (R0_target > 1) {
        geom_vline(
          xintercept = current_prediction$PredictedSize,
          colour = "red",
          linetype = "dashed",
          linewidth = 1
        )
      }
    } +
    
    labs(
      title = paste("Final Outbreak Size: R0 =", R0_target),
      subtitle = "100 simulations",
      x = "Number of newly infected individuals",
      y = "Frequency"
    ) +
    
    theme_minimal()
  
  print(p)
}

### r-final-outbreak-selected
selected_R0 <- c(0.8, 1.5, 3)

plot_data <- outbreak_data %>%
  filter(as.numeric(as.character(R0)) %in% selected_R0) %>%
  mutate(R0 = factor(R0, levels = as.character(selected_R0)))

prediction_data <- final_size_prediction %>%
  filter(as.numeric(as.character(R0)) %in% selected_R0,
         as.numeric(as.character(R0)) > 1) %>%
  mutate(R0 = factor(R0, levels = as.character(selected_R0)))

ggplot(plot_data, aes(x = OutbreakSize)) +
  
  geom_histogram(
    binwidth = 2,
    boundary = 0,
    fill = "skyblue",
    colour = "black"
  ) +
  
  geom_vline(
    data = prediction_data,
    aes(xintercept = PredictedSize),
    colour = "red",
    linetype = "dashed",
    linewidth = 1
  ) +
  
  facet_wrap(~ R0, scales = "free_y") +
  
  labs(
    title = "Distribution of Final Outbreak Sizes",
    subtitle = "100 simulations for each R0 value",
    x = "Number of newly infected individuals",
    y = "Frequency"
  ) +
  
  theme_minimal() +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )

### r-minor-outbreak
library(dplyr)
library(ggplot2)

# Parameters
N <- 500
K <- 5

# Calculate simulated and theoretical probabilities
minor_data <- outbreak_data %>%
  mutate(R0 = as.numeric(as.character(R0))) %>%
  group_by(R0) %>%
  summarise(
    P_simulated = mean(OutbreakSize < K),
    .groups = "drop"
  ) %>%
  mutate(
    P_theoretical = pmin(1, 1 / R0)
  )

# Plot comparison
ggplot(minor_data, aes(x = R0)) +
  
  geom_line(
    aes(y = P_simulated, colour = "Simulation"),
    linewidth = 0.9
  ) +
  
  geom_point(
    aes(y = P_simulated, colour = "Simulation"),
    size = 2.5
  ) +
  
  geom_line(
    aes(y = P_theoretical, colour = "Branching approximation"),
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  
  scale_colour_manual(
    values = c(
      "Simulation" = "#0072B2",
      "Branching approximation" = "#D55E00"
    ),
    name = NULL
  ) +
  
  scale_x_continuous(
    breaks = R0_values
  ) +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  
  labs(
    title = "Minor Outbreak Probability",
    subtitle = "N = 500; Recovered < 5",
    x = expression(R[0]),
    y = "Probability"
  ) +
  
  theme_classic() +
  
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold")
  )
