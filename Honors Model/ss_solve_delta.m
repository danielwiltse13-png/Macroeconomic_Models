%Root finder for delta

%Uncomment for testing
% clear; clc; close all;

% Test Parameters

%Uncomment for testing
% beta  = 0.99;
% psi    = 0.12;
% lambda = 0.6;
% mu     = 0.6;
% zeta   = 0.44;
% z      = 0.3;
% kappa  = 0.05;      
% phi    = 0.7;
% alpha  = 0.05;
% omega  = 6;

function[delta_ss, w_ss, j_nn] = ...
    ss_solve_delta(beta, psi, lambda, mu, ...
    zeta, z, kappa, phi, omega, alpha)

%Steady State Value
Lambda = beta;
Delta = omega/(omega-1);
A = 1;


% Defining the residual function

f = @(delta) phi .* delta.^(1-lambda);
q = @(delta) phi .* delta.^(-lambda);
w = @(delta) Delta.^(-1).*A+(((1-alpha).*kappa)./q(delta)).*((1-psi).*Lambda-1);
m = @(delta) (1-f(delta))/f(delta);
j = @(delta) (z.*m(delta)-(1-psi).*Lambda.*z.*m(delta)+w(delta))./(zeta.*m(delta)-(1-psi)*zeta*Lambda.*m(delta)+1);
res = @(delta) w(delta) - ((1-mu).*(z+(1-zeta).*j(delta))+mu.*(Delta^(-1).*A+(1-psi).*Lambda.*delta.*(1-alpha).*kappa)); 

%Defining and bounding delta

delta_hi = phi^(-1/(1-lambda));
delta_lo = phi^(1/lambda);
 

%Graphing the zero
% delta = linspace(delta_lo, delta_hi, 1000);
% plot(delta,res(delta));
% yline(0, 'r');
% xlabel('delta'); ylabel('residual')

%Numerical solver
delta_ss = fzero(res, [delta_lo, delta_hi]);
w_ss = w(delta_ss);
j_sn = j(delta_ss); %Jaxon-Smith Njigba reference lol 
j_nn = j_sn; %Go Hawks #12

end



