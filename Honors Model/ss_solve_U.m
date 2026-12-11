%Root finder for U

%Uncomment for testing
% clear; clc; close all;

%Test Parameters

%Uncomment for testing
% beta  = 0.99;
% psi    = 0.12;
% lambda = 0.6;
% zeta   = 0.44;
% z      = 0.3;
% kappa  = 0.05; 
% gamma = 1;
% Gamma = 1;
% phi    = 0.7;
% alpha  = 0.05;
% omega  = 6;
% eta = 2;
% D = 1;
% G_bar = 0.2;

function[U_ss, N_ss, C_ss, h_ss] = ...
    ss_solve_U( psi, zeta, ...
    kappa, gamma, Gamma, j, D, G_bar, delta, eta, f)

%Uncomment for testing
% f = phi * delta^(1-lambda);
% q = phi * delta^(-lambda);
% w = Delta^(-1)*A+(((1-alpha)*kappa)/q)*((1-psi)*Lambda-1);
% m = (1-f)/f;
% j = (z*m-(1-psi)*Lambda*z*m+w)/(zeta*m-(1-psi)*zeta*Lambda*m+1);


%Defining residual function
a = f/psi+zeta*(1-f);
h = @(U) D*(1-a*U);
N = @(U) (f.*U)./psi;
C = @(U) (D.*Gamma.*(h(U)).^(-gamma)./j).^(-1./eta);
res = @(U) N(U) - C(U) - kappa.*(delta.*U)-G_bar;

%Putting U on a grid
Ulo = 1e-8;
Uhi = 1/(1+(1-psi)*(f/psi))-1e-8;


%Graphing the zero
% U = linspace(Ulo, Uhi, 10000);
% plot(U, res(U));
% yline(0, 'r');
% xlabel('U'); ylabel('residual')

%Numerical solver
U_ss = fzero(res, [Ulo, Uhi]);
h_ss = h(U_ss);
C_ss = C(U_ss);
N_ss = N(U_ss);
end