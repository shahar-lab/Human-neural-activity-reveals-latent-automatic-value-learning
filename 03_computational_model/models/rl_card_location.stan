data {

 int<lower=1> Ndata;      // Total number of trials (for all subjects)
  int<lower=1> Nsubjects; //number of subjects

  int<lower=2> Narms; //number of overall alternatives

  int<lower=2> Nraffle; //number of cards offered per trial

  array [Ndata] int<lower=1, upper=Nsubjects> subject_trial; // Which subject performed each trial

  //Behavioral data:

  array[Ndata] int<lower=0> ch_card; //index of which card was chosen coded 1 to 4

  array[Ndata] int<lower=0> ch_key; //index of which card was chosen coded 1(left) to 2(right)

  array[Ndata] real<lower=0> scaled_reward; //outcome (1 to 100 divided by 100)

  array[Ndata] int<lower=0> card_left; //offered card in left location (1-4)

  array[Ndata] int<lower=0> card_right; //offered card in right location (1-4)

  array [Ndata] int <lower=0,upper=1> first_trial; // binary indicator to reset values

  array[Ndata] int<lower=0> selected_offer; // 0 for left location is chosen or 1 for right location is chosen

}

parameters {
    // Group-level (population) parameters
  real mu_alpha;        //  learning rate
  real mu_beta_card;     // inverse temperature on card value
  real mu_beta_key;      // inverse temperature on key value
  real mu_explore_card; //reward-independent tendency to repeat the same card
  real mu_explore_key; //reward-independent tendency to repeat the same location

  // Group-level standard deviations (for subject-level variability)
  real<lower=0> sigma_alpha;
  real<lower=0> sigma_beta_card;
  real<lower=0> sigma_beta_key;
  real<lower=0> sigma_explore_card;
  real<lower=0> sigma_explore_key;

// individual-level parameters (random effects in standard normal space)
  vector[Nsubjects] alpha_raw;
  vector[Nsubjects] beta_card_raw;
  vector[Nsubjects] beta_key_raw;
  vector[Nsubjects] explore_card_raw;
  vector[Nsubjects] explore_key_raw;

}


transformed parameters {
  //individual-level values
  vector<lower=0,upper=1>[Nsubjects] alpha_sbj;
  vector[Nsubjects] beta_card_sbj;
  vector[Nsubjects] beta_key_sbj;
  vector[Nsubjects] explore_card_sbj;
  vector[Nsubjects] explore_key_sbj;

 alpha_sbj = inv_logit(mu_alpha +sigma_alpha* alpha_raw); //transformed to 0-1
 beta_card_sbj = (mu_beta_card +sigma_beta_card* beta_card_raw);
 beta_key_sbj = (mu_beta_key +sigma_beta_key* beta_key_raw);
 explore_card_sbj = (mu_explore_card + sigma_explore_card * explore_card_raw);
 explore_key_sbj = (mu_explore_key + sigma_explore_key * explore_key_raw);

  real alpha_t; //trial-by-trial parameter based on the current subject
	real beta_card_t;
  real beta_key_t;
  real explore_card_t;
  real explore_key_t;

  //feature-specific prediction errors
 vector [Ndata] PE_card;
  vector [Ndata] PE_key;


  //the difference in net value between the two offered options (right - left)
  vector [Ndata] Qnet_diff;

  //save for later
  vector [Ndata] Qkeys_diff;
  vector [Ndata] Qcards_diff;
  vector [Ndata] Qcard_ch;
  vector [Ndata] Qkey_ch;

  vector [Narms] Q_cards; //vector of values for the 4 cards
  vector [Nraffle] Q_cards_offered; //vector of values for the 2 currently offered cards
  vector [Nraffle] Q_keys; // vector of values for left and for right

  vector [Narms] E_cards; //vector of one-trial-back exploration/perseveration card tendencies
  vector [Nraffle] E_cards_offered;
  vector [Nraffle] E_keys; //vector of one-trial-back exploration/perseveration key tendencies

  vector [Nraffle] Qnet;

    for (t in 1:Ndata) {
    //loop on all trials in dataset, using the parameter of the current individual
    alpha_t = alpha_sbj[subject_trial[t]];
		beta_card_t = beta_card_sbj[subject_trial[t]];
		beta_key_t=beta_key_sbj[subject_trial[t]];
		explore_card_t=explore_card_sbj[subject_trial[t]];
		explore_key_t=explore_key_sbj[subject_trial[t]];

  if (first_trial[t] == 1) {
    //reset all values on task start
      Q_cards=rep_vector(0.5, Narms);
      Q_keys=rep_vector(0.5, Nraffle);

      E_cards=rep_vector(0, Narms);
      E_keys=rep_vector(0, Nraffle);
    }
          Q_cards_offered[1]=Q_cards[card_left[t]];
          Q_cards_offered[2]=Q_cards[card_right[t]];

          E_cards_offered[1]=E_cards[card_left[t]];
          E_cards_offered[2]=E_cards[card_right[t]];

          //integrating all values to a net value
          Qnet=beta_card_t*Q_cards_offered+beta_key_t*Q_keys+E_cards_offered+E_keys;

        Qnet_diff[t]  = Qnet[2]-Qnet[1]; //higher values of Qdiff correspond to higher chance to choose right option.

 Qcard_ch[t]=Q_cards[ch_card[t]];
 Qkey_ch[t]=Q_keys[ch_key[t]];

 Qcards_diff[t]=Q_cards[card_right[t]]-Q_cards[card_left[t]];
 Qkeys_diff[t]=Q_keys[2]-Q_keys[1];

  //calculating PEs
 PE_card[t] =scaled_reward[t] - Q_cards[ch_card[t]];

 PE_key[t]  =scaled_reward[t] - Q_keys[ch_key[t]];

 Q_cards[ch_card[t]] += alpha_t * PE_card[t]; //update card_value according to reward
 Q_keys[ch_key[t]]   += alpha_t * PE_key[t]; //update key value according to reward

  //perfect decay: exploration/perseveration tendency only reflects the immediately preceding trial
  E_cards=rep_vector(0, Narms);
  E_keys=rep_vector(0, Nraffle);

 E_cards[ch_card[t]]+=explore_card_t;
 E_keys[ch_key[t]]+=explore_key_t;


}
}

model {

  // Priors for group-level parameters
  mu_alpha ~ normal(0, 3);
  mu_beta_card ~ normal(0, 3);
  mu_beta_key ~ normal(0, 3);
  mu_explore_card ~ normal(0, 3);
  mu_explore_key ~ normal(0, 3);

  // Priors for group-level standard deviations
  sigma_alpha ~ normal(0, 2);
  sigma_beta_card ~ normal(0, 2);
  sigma_beta_key ~ normal(0, 2);
  sigma_explore_card ~ normal(0, 2);
  sigma_explore_key ~ normal(0, 2);

  // Priors for subject-specific effect
  alpha_raw~normal(0,1);
  beta_card_raw~normal(0,1);
  beta_key_raw~normal(0,1);
  explore_card_raw~normal(0,1);
  explore_key_raw~normal(0,1);

  for (n in 1:Ndata) {
    if(first_trial[n]!=1){
      //update parameters based on all but the first trial in each block, where all values are reset
    target+= bernoulli_logit_lpmf(selected_offer[n] |  Qnet_diff[n]);
  }
  }


}

generated quantities {
  vector[Ndata] log_lik;
  for (n in 1:Ndata) {
    if(first_trial[n]!=1){
    //calculate log likelihood based on all but the first trial in each block, where all values are reset
    log_lik[n] = bernoulli_logit_lpmf(selected_offer[n] | Qnet_diff[n]);
  }
  }
}
