/* 

TANK with Dynamic Government Borrowing

Daniel Wiltse


*/

//Endogenous VARs

var A $A$ (long_name='Total Factor Productivity')
Y $Y$ (long_name='Output')
C $C$ (long_name='Aggregate Consumption')
Ch $C^h$ (long_name='Hand-to-Mouth Consumption')
Cu $C^u$ (long_name='Unconstrained Consumption')
N $N$ (long_name='Aggregate Labor')
Nu $N^u$ (long_name='Unconstrained Labor')
Nh $N^h$ (long_name='Hand-to-Mouth Labor')
Tu $T^u$ (long_name='Unconstrained Taxes')
Th $T^h$ (long_name='Hand-to-Mouth Taxes')
W $W$ (long_name='Real Wage')
G $G$ (long_name='Government Spending')
pi $\pi$ (long_name='Inflation')
Bg $B^g$ (long_name='Government Debt')
i $i$ (long_name='Nominal Interest Rate')
mc $mc$ (long_name='Marginal Cost')
Den $X_2$ (long_name='Price Setting Denominator')
Num $X_1$ (long_name='Price Setting Numerator')
Pstar $P^*$ (long_name='Reset Price')
vp $v^p$ (long_name='Price Dispersion');

//Exogenous VARs

varexo epsilon_i epsilon_g epsilon_a epsilon_h;

//Parameters

parameters beta alpha omega theta phi phi_b phi_pi phi_g sigma_i sigma_a sigma_g sigma_h rho_i rho_a rho_g rho_h psi_g psi_b chi eta;

alpha = 0.60;
beta = 0.99;
omega = 11;
eta = 1;
chi = 1;
theta = 1;
phi = 0.75;
psi_g = 0.2;
psi_b = 0.6;
rho_a = 0.9;
rho_g = 0.8;
rho_i = 0.8;
rho_h = 0.8;
phi_pi= 1.5;
phi_b = 0.1;
phi_g = 0.1;
sigma_a = 0.01;
sigma_g = 0.01;
sigma_i = 0.0025;
sigma_h = 0.02;

//Model Block

model;
    #i_ss = 1/beta - 1;
    #pi_ss = 1;
    #lamda = beta*(Cu(+1)/Cu)^(-eta);
    theta*Nu^chi=Cu^(-eta)*W;
    1 = lamda*(1+i)*(1/pi(+1));
    theta*Nh^chi=Ch^(-eta)*W;
    Ch = W*Nh-Th;
    Num = mc*Y+phi*lamda*pi(+1)^omega*Num(+1);
    Den = Y + phi*lamda*pi(+1)^(omega-1)*Den(+1);
    Pstar = (omega/(omega-1))*(Num/Den);
    mc = W/A;
    i = (1-rho_i)*i_ss+rho_i*i(-1)+(1-rho_i)*phi_pi*(log(pi)-log(pi_ss))+sigma_i*epsilon_i;
    G + (1+i(-1))*(1/pi)*Bg(-1) = Tu+Th+Bg;
    vp*Y = A*N;
    vp = (1-phi)*Pstar^(-omega) + phi* pi^(omega)*(vp(-1));
    1 = (1-phi)*Pstar^(1-omega)+phi*pi^(omega-1);
    N = alpha*Nu+(1-alpha)*Nh;
    C = alpha*Cu + (1-alpha)*Ch;
    Y = C + G;
    log(A) = rho_a*log(A(-1))+sigma_a*epsilon_a;
    log(G) = (1-rho_g)*log(STEADY_STATE(G)) + rho_g * log(G(-1)) + sigma_g*epsilon_g;
    Tu = STEADY_STATE(Tu) + phi_b * (Bg(-1)-STEADY_STATE(Bg))/STEADY_STATE(Bg) + phi_g * (G - STEADY_STATE(G))/STEADY_STATE(G);
    Th = (1-rho_h)*STEADY_STATE(Th) + rho_h*Th(-1) - sigma_h * epsilon_h;
end;

// Steady State

steady_state_model;
    pi = 1;
    i = 1/beta - 1;
    mc = (omega-1)/omega;
    W = mc;
    Pstar = 1;
    vp = 1;
    A = 1;
    [N, Nh] = solve_ss(alpha, chi, theta, eta, psi_g, W);
    Nu = 1/alpha*N - (1-alpha)/alpha * Nh;
    Y = N;
    Num = mc*Y/(1-phi*beta);
    Den = Y/(1-phi*beta);
    G = psi_g*N;
    C = (1-psi_g)*N;
    Ch = W*Nh - (1-alpha)*psi_g*N;
    Cu = 1/alpha*C - (1-alpha)/alpha*Ch;
    Tu = alpha*psi_g*N+(1-beta)/beta*psi_b*N;
    Th = (1-alpha)*psi_g*N;
    Bg = psi_b*N;
end;

steady;
check;

// Shocks

shocks;
    var epsilon_a = 1;
    var epsilon_g = 1;
    var epsilon_i = 1;
    var epsilon_h = 1;
end;

// Simulation


stoch_simul(irf = 20, order = 1) Y C Th Tu N pi W Bg i mc;
    

