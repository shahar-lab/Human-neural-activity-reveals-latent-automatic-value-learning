# Step 2.2 - payoff schedule (Figure 1B)
#
# Expected value (mean payoff) of each card across the 400 trials of payoff
# schedule 1, with the rewards actually shown (faint).
#
# In:  data/behavior/randomwalk/randomwalk1.csv        rewards shown on each trial
#      data/behavior/randomwalk/randomwalk1_means.csv  underlying mean payoffs
# Out: figures/Fig1B_random_walk.pdf

source("setup.R")

read_walk <- function(f, type) {
  read_csv(data_path("behavior", "randomwalk", f), show_col_types = FALSE) %>%
    rename_with(tolower) %>%
    pivot_longer(-trial, names_to = "card", values_to = "points") %>%
    mutate(type = type)
}

walk <- bind_rows(read_walk("randomwalk1_means.csv", "Mean"),
                  read_walk("randomwalk1.csv", "Reward")) %>%
  mutate(card = factor(card, levels = c("circle", "square", "triangle", "star"),
                       labels = c("Circle", "Square", "Triangle", "Star")))

p <- ggplot(walk, aes(trial, points, colour = card)) +
  geom_line(data = ~ filter(.x, type == "Reward"), linewidth = 1, alpha = 0.2) +
  geom_line(data = ~ filter(.x, type == "Mean"), linewidth = 1) +
  scale_colour_brewer(palette = "Set1", name = "Shape") +
  labs(x = "Trial number", y = "Reward (points)") +
  theme_bw(base_size = 14) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())

save_figure("Fig1B_random_walk.pdf", p, width = 8, height = 3.5)
