% Parameters
alpha = 0.70;
beta = 0.99;
omega = 11;
eta = 1;
chi = 1;
psi_g = 0.2;
theta = 1;
psi_b = 0.6;

% Solver
W = (omega-1)/omega;
[N, Nh] = solve_ss(alpha, chi, theta, eta, psi_g, W);

% Define Parameters
G_ss = psi_g*N;
Bg_ss = psi_b*N;
Tu_ss = alpha*psi_g*N + (1-beta)/beta*psi_b*N;
Th_ss = (1-alpha)*psi_g*N;