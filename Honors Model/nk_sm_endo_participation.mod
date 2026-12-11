//  New Keynesian Model with Search and Match Friction and Endogenous Labor Market Participation \\
//  Daniel Wiltse // Macalester Economics
//  Dynare 7.1


// Endogenous Variables
var A $A$ (long_name = 'Total Factor Productivity')
alpha $\alpha$ (long_name = 'Hiring Subsidy')
Y $Y$ (long_name = 'Output')
C $C$ (long_name = 'Aggregate Consumption')
N $N$ (long_name = 'Aggregate Labor Supply')
R $R$ (long_name = 'Nominal Interest Rate')
b $b$ (long_name = 'Real Bonds')
Lambda $\Lambda$ (long_name = 'Stochastic Discount Factor')
V $V$ (long_name = 'Vacancies')
Pi $\Pi$ (long_name = 'Inflation')
tau $\tau$ (long_name = 'Real Taxes')
num $num$ (long_name = 'Numerator of Reset Price')
den $den$ (long_name = 'Denominator of Reset Price')
U $U$ (long_name = 'Beginning of Period Unemployment')
u $u$ (long_name = 'End of Period Unemployment')
q $q$ (long_name = 'Job Filling Rate')
f $f$ (long_name = 'Job Finding Rate')
delta $\delta$ (long_name = 'Labor Market Tightness')
w $w$ (long_name = 'Real Wage')
Delta $\Delta$ (long_name = 'Retailer Markup')
chi $\chi$ (long_name = 'Price Dispersion')
pstar $p^\star$ (long_name = 'Reset Price Ratio')
s $s$ (long_name = 'Labor Market Partipation')
h $h$ (long_name = 'Home Production')
G $G$ (long_name = 'Government Spending')
j $j$ (long_name = 'Value of a Home Producer')
ps $ps$ (long_name = 'Primary Surplus')
ui $ui$ (long_name = 'Real Unemployment Payouts')
sub $sub$ (long_name = 'Subsidy Payout');


// Shocks
varexo epsilon_A epsilon_G epsilon_alpha; 

// Parameters
parameters D beta b_Y_ratio eta psi phi omega kappa theta xi nu_pi z nu_y sigma_a lambda mu rho_alpha rho_a sigma_alpha Gamma gamma zeta sigma_G rho_G alpha_bar;
beta = 0.99; // Campolni Gnocchi 2014
omega = 6; // 20% Markup
zeta = 0.44; // Campolni 2011
lambda = 0.4; // Blanchard Diamond 1991
mu = 0.5; // Campolni 2011
psi = 0.07; // Hall 1995
kappa = 0.07; //
phi = 0.6; // 
eta = 2; // Campolni 2011
theta = 0.67; // Campolni 2011
sigma_a = 0.01; 
sigma_alpha = 0.1;
sigma_G = 0.01; 
rho_a = 0.9;
Gamma = 0.02; // 
rho_alpha = 0.9;
alpha_bar = 0.01; // Campolni 2011
rho_G = 0.9; // Campolni 2011
nu_y = 0.125; // Campolni 2011
nu_pi = 0.25; // Campolni 2011
z = 0.2; // 
gamma = 5; // Campolni 2011
xi = 0; // Campolni 201
D = 1; 
b_Y_ratio = 0.6; // Campolni 2011

model; 
[name = 'Bond Euler'] 1 = Lambda*R/Pi(+1);
[name = 'Stochastic Discount Factor'] Lambda = beta*(C/C(+1))^eta;
[name = 'Goods Value of Homeproducer'] j = (D*Gamma*h^(-gamma))/C^(-eta);
[name = 'FOC on Participation'] (zeta*j-z)*((1-f)/f) = (1-psi)*Lambda*(zeta*j(+1)-z)*((1-f(+1))/f(+1))+w-j;
[name = 'Home Production Function'] h = D*(1-N-zeta*u);
[name = 'Wage Bargaining'] w = (1-mu)*(z+ (1-zeta)*j)+mu*(Delta^(-1)*A+(1-psi)*Lambda*delta(+1)*(1-alpha(+1))*kappa);
[name = 'Dispersion Distorted Production Function'] Y = chi^(-1)*A*N;
[name = 'Price Dispersion'] chi = (1-theta)*pstar^(-omega)+theta*Pi^omega*chi(-1);
[name = 'Reset Price'] pstar = (omega/(omega-1))*(num/den);
[name = 'Num Reset Price'] num = Delta^(-1)*Y+theta*Lambda*Pi(+1)^omega*num(+1);
[name = 'Den Reset Price'] den = Y+theta*Lambda*Pi(+1)^(omega-1)*den(+1);
[name = 'Inflation Law of Motion'] 1 = (1-theta)*pstar^(1-omega)+theta*Pi^(omega-1);
[name = 'Vacancy Posting Condition'] ((1-alpha)*kappa)/q = Delta^(-1)*A-w+(1-psi)*Lambda*(((1-alpha(+1))*kappa)/q(+1));
[name = 'Monetary Rule'] R = STEADY_STATE(R)*(Pi/STEADY_STATE(Pi))^nu_pi*(Y/STEADY_STATE(Y))^nu_y;
[name = 'Fiscal Rule'] tau = STEADY_STATE(tau)*(b/STEADY_STATE(b))^xi;
[name = 'Government Budget'] b + tau = alpha*kappa*V+R(-1)*(b(-1)/Pi)+u*z+G;
[name = 'Aggregate Resource Constraint'] Y = C + kappa*V + G;
[name = 'Beginning of Period Unemployment'] U = s - (1-psi)*N(-1);
[name = 'End of Period Unemployment'] u = s - N;
[name = 'Labor Law of Motion'] N = (1-psi)*N(-1)+q*V;
[name = 'Vacancy Filling Rate'] q = phi*(U/V)^lambda;
[name = 'Job Finding Rate'] f = phi*(V/U)^(1-lambda);
[name = 'Labor Market Tightness'] delta = V/U;
[name = 'Productivity AR1'] log(A) = rho_a*log(A(-1))+sigma_a*epsilon_A;
[name = 'Subsidy AR1'] alpha = rho_alpha*alpha(-1)+(1-rho_alpha)*alpha_bar+sigma_alpha*epsilon_alpha;
[name = 'Government Spending AR1'] log(G) = rho_G*log(G(-1))+(1-rho_G)*log(STEADY_STATE(G))+sigma_G*epsilon_G;
[name = 'Primary Surplus'] ps = tau - alpha*kappa*V - u*z - G;
[name = 'Unemployment Benefit Payouts'] ui = u*z;
[name = 'Subsidy Payouts'] sub = alpha*kappa*V;
end;

steady_state_model;
A = 1;
Pi = 1;
Lambda = beta;
R = (1/beta);
pstar = 1;
chi = 1;
Delta = omega/(omega-1);
G = 0.2;
alpha = alpha_bar;

[delta, w, j] =  ss_solve_delta(beta, psi, lambda, mu, zeta, z, kappa, phi, omega, alpha);
q = phi*(delta)^(-lambda);
f = phi*(delta)^(1-lambda);
[U, N, C, h] = ss_solve_U(psi, zeta, kappa, gamma, Gamma, j, D, G, delta, eta, f);
u = (1-f)*U;
s = U + (1-psi)*N;
V = delta*U;
Y = N;

num = Delta^(-1)*Y*(1-theta*Lambda)^(-1);
den = Y*(1-theta*Lambda)^(-1);

b = b_Y_ratio*Y;
tau = alpha*kappa*V+ (R-1)*b + u*z + G;
ps = tau - alpha*kappa*V - u*z - G;
ui = u*z;
sub = alpha*kappa*V;
end;


shocks;
var epsilon_A = 1;
var epsilon_G = 1;
var epsilon_alpha = 1;
end;

steady;
check;


stoch_simul(order = 1, irf=40) Y, C, ui, sub, b, N, u, Pi, ps;

// Command to save an irf: irf1 = oo_.irfs; save irf_ampf irf1




