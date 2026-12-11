//RANK NK Model

// Endogenous Vars
var gap Y YF A N mc w i pi r rstar;

// Exogenous Vars
varexo epsilon_A epsilon_R;


// Parameters
parameters chi gamma nu_pi nu_gap theta beta rho_A sigma_A sigma_R eta;

chi = 2;
eta = 1.25;
gamma = 0.75;
nu_pi = 1.5;
nu_gap = 0.75;
theta = 0.75;
beta = 0.99;
rho_A = 0.9;
sigma_A = 0.01;
sigma_R = 0.01;

// Model Block

model(linear);
    # kappa = (1-theta)*(1-beta*theta)*(eta+chi)/theta;
    pi = kappa*gap+beta*pi(+1);
    gap = gap(+1)-r;
    gap = Y - YF;
    r = (1/eta)*(beta*i-pi(+1))+ rstar;
    YF = (1+chi)/(eta+chi)*A;
    rstar = (1+chi)*(1-rho_A)/(eta+chi)*A;
    Y = A+N;
    w = eta*Y +chi*N;
    mc = (eta+chi)*(Y-YF);
    i = gamma*i(-1) + (1-gamma)*nu_pi*pi + (1-gamma)*nu_gap*gap - sigma_R*epsilon_R;
    A = rho_A*A(-1) + sigma_A*epsilon_A;
end;

//Steady State Block

steady_state_model;
    gap = 0;
    Y = 0;
    YF = 0;
    w = 0;
    A = 0;
    N = 0;
    mc = 0;
    i = 0;
    pi = 0;
    rstar =0; 
    r = 0;
end;

steady;
check;

//Shocks block

shocks;
    var epsilon_A = 1;
    var epsilon_R = 1;
end;

//Simulation block

stoch_simul(order = 1, irf = 20);
