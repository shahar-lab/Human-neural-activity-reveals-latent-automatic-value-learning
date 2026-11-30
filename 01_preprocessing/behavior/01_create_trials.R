# Step 1a - behavioral preprocessing (Methods, "Data Treatment")
#
# Reads the raw task files of both sites, codes every trial, and applies the
# preregistered exclusion criteria:
#   trials:       no response, RT < 300 ms or RT > 4000 ms
#   participants: < 80% valid trials, or the same / the other response key on
#                 > 70% of consecutive trials (stay_location > .70 or < .30)
#   EEG-based:    no usable EEG (listed in data/behavior/participants.csv)
#
# In:  data/behavior/raw/{tel_aviv,leiden}/*.csv
#      data/behavior/randomwalk/randomwalk{1,2}.csv
#      data/behavior/participants.csv
# Out: outputs/01_preprocessing/{site}_trials_filtered.csv
#      outputs/01_preprocessing/exclusions.csv
#
# Card codes: 1 circle, 2 star, 3 triangle, 4 square.
# Location codes: 1 left, 2 right (ch_location); selected_offer = 0 left / 1 right.

source("setup.R")

map_shape_to_card <- function(shape) {
  case_when(
    shape == "circle"   ~ 1,
    shape == "star"     ~ 2,
    shape == "triangle" ~ 3,
    shape == "square"   ~ 4,
    TRUE ~ NA_real_
  )
}

subject_from_file <- function(f) sub("\\.csv$", "", basename(f))

# variables shared by both sites, computed from the coded choice columns
code_trials <- function(df) {
  df %>%
    mutate(
      unch_card             = if_else(ch_location == 2, card_left, card_right),
      selected_offer        = ch_location - 1,
      stay_card             = ch_card == lag(ch_card),
      stay_location         = ch_location == lag(ch_location),
      scaled_reward_oneback = lag(scaled_reward),
      abs_diff_ev           = abs(ev_left - ev_right),
      ev_ch                 = if_else(ch_location == 1, ev_left, ev_right),
      ev_unch               = if_else(ch_location == 1, ev_right, ev_left),
      accuracy              = 1 * (ev_ch >= ev_unch),
      reoffer_ch_card       = lag(ch_card) == card_left | lag(ch_card) == card_right,
      reoffer_unch_card     = lag(unch_card) == card_left | lag(unch_card) == card_right
    ) %>%
    select(subject, trial, card_left, card_right, ch_card, ch_location,
           selected_offer, rt, scaled_reward, scaled_reward_oneback,
           stay_card, stay_location, reoffer_ch_card, reoffer_unch_card,
           accuracy, ev_left, ev_right, abs_diff_ev, ev_ch, ev_unch)
}

# ---- Tel Aviv (PsychoPy log; reward_1/reward_2 = payoff of each offered card on this trial) ----
read_tel_aviv <- function(f) {
  read.csv(f) %>%
    mutate(
      subject       = subject_from_file(f),
      scaled_reward = reward / 100,
      card_left     = map_shape_to_card(shape_1),
      card_right    = map_shape_to_card(shape_2),
      ch_card       = map_shape_to_card(chosen_shape),
      ch_location   = if_else(chosen_location == "left", 1, 2),
      rt            = suppressWarnings(as.numeric(rt)),   # seconds; "None" = no response
      ev_left       = reward_1,
      ev_right      = reward_2
    ) %>%
    code_trials()
}

# ---- Leiden (Expyriment log; payoffs looked up in the payoff schedule) ----
rw <- lapply(1:2, function(i)
  read.csv(data_path("behavior", "randomwalk", paste0("randomwalk", i, ".csv"))) %>%
    rename_with(tolower))
rw_long <- lapply(rw, pivot_longer, -trial, names_to = "card_name", values_to = "ev")

read_leiden <- function(f) {
  df_raw <- read.csv(f)

  # which of the two payoff schedules this participant played: the one whose
  # expected value of the chosen card correlates best with the outcomes
  chosen_ev <- function(rwl) {
    df_raw %>% select(trial, choice) %>%
      left_join(rwl, by = c("trial", "choice" = "card_name")) %>% pull(ev)
  }
  r <- sapply(rw_long, function(rwl) cor(df_raw$outcome, chosen_ev(rwl), use = "complete.obs"))
  rw_wide <- rw[[which.max(r)]]

  ev_of <- function(shape, circle, star, triangle, square) {
    case_when(shape == "circle" ~ circle, shape == "star" ~ star,
              shape == "triangle" ~ triangle, shape == "square" ~ square)
  }

  df_raw %>%
    left_join(rw_wide, by = "trial") %>%
    mutate(
      subject       = subject_from_file(f),
      scaled_reward = outcome / 100,
      card_left     = map_shape_to_card(left),
      card_right    = map_shape_to_card(right),
      ch_card       = map_shape_to_card(choice),
      ch_location   = if_else(resp == 0, 1, 2),
      rt            = as.numeric(rt) / 1000,                # ms -> s
      ev_left       = ev_of(left,  circle, star, triangle, square),
      ev_right      = ev_of(right, circle, star, triangle, square)
    ) %>%
    code_trials()
}

readers <- list(tel_aviv = read_tel_aviv, leiden = read_leiden)

participants <- read_csv(data_path("behavior", "participants.csv"), show_col_types = FALSE)

exclusions <- list()
for (site in SITES) {
  files <- sort(list.files(data_path("behavior", "raw", site), pattern = "\\.csv$", full.names = TRUE))
  df_raw <- bind_rows(lapply(files, readers[[site]]))

  eeg_excluded <- participants %>%
    filter(site == !!site, !is.na(eeg_exclusion)) %>% pull(subject)

  df <- df_raw %>%
    filter(!is.na(rt), !is.na(ch_location), !is.na(ch_card), !is.na(scaled_reward),
           rt > 0.3, rt < 4) %>%
    group_by(subject) %>%
    mutate(
      exclude_trial_omission = n() / 400 < 0.8,
      exclude_key_rep        = mean(stay_location, na.rm = TRUE) > 0.7 |
                               mean(stay_location, na.rm = TRUE) < 0.3,
      exclude_eeg            = subject %in% eeg_excluded
    ) %>%
    ungroup()

  excl <- df %>%
    distinct(subject, exclude_trial_omission, exclude_key_rep, exclude_eeg) %>%
    mutate(site = site)
  exclusions[[site]] <- excl

  df <- df %>%
    filter(!exclude_trial_omission, !exclude_key_rep, !exclude_eeg) %>%
    select(-starts_with("exclude_")) %>%
    arrange(subject, trial)

  cat(sprintf(
    "%s: %d participants, %d trials kept of %d (removed: %d omission, %d key repetition, %d EEG)\n",
    site, n_distinct(df$subject), nrow(df), nrow(df_raw),
    sum(excl$exclude_trial_omission), sum(excl$exclude_key_rep), sum(excl$exclude_eeg)))

  write_csv(df, output_path("01_preprocessing", paste0(site, "_trials_filtered.csv")))
}

write_csv(bind_rows(exclusions), output_path("01_preprocessing", "exclusions.csv"))
