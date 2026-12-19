%% =====================================================================
%  Stochastic thresholds at the estimate (Section 4.6, "Thresholds at
%  the estimate"; Theorems 3.9, 3.12 and 3.13)
%  Run by typing  dengue_thresholds  in the Command Window.
%
%  Computes, for the model without seasonal forcing and without control:
%    s0      leading eigenvalue of F - V (deterministic growth rate)
%    ell     constant of equation (eq:kconst), from the left Perron vector
%    Delta   = ell * (2 Phi(v/2) - 1), v = sigma_X / sqrt(2 theta_X)
%    T_s = s0 + Delta (extinction if < 0), T_p = s0 - Delta (persistence if > 0)
%    the top Lyapunov exponent of dz/dt = (Z(t) F - V) z, by simulation
%  at the estimate, and with transmission scaled so that R0 takes values
%  from 1.4 to 0.8.  File needed: final_estimates.csv
%% =====================================================================
function dengue_thresholds()
clc;  rng(2033);
F = struct('mu',0.0002512,'g',1.1864,'xi',0.55,'th',1.0938,'psi',1.4,'eta',0.8, ...
           'phiD',2.87,'bH',0.375,'bD',0.375,'tau',21.12362,'alpha',0.56392, ...
           'muA',1.41218,'muD',0.21,'epsD',0.7);
E = readtable('final_estimates.csv');  E = sortrows(E, 'loglik_pen', 'descend');
K = E.Khab(1);  sigX = E.sigX(1);  thX = E.thX(1);
v = sigX / sqrt(2*thX);

% next-generation matrices at the disease-free equilibrium
mu = F.mu;  mut = F.muD;  q = F.epsD + mut;
Rv = F.alpha*F.tau/((F.alpha + F.muA)*mut);
m0 = F.alpha*K*(F.alpha + F.muA)/F.muA*(Rv - 1)/mut;
p2 = F.g + mu;  p3 = F.th + mu;  p4 = F.psi + mu;
Fm = zeros(5);  Fm(1,5) = F.phiD*F.bH;
Fm(4,2) = F.eta*F.phiD*F.bD*m0;  Fm(4,3) = F.phiD*F.bD*m0;
V  = [p2 0 0 0 0; -F.xi*F.g p3 0 0 0; -(1-F.xi)*F.g 0 p4 0 0; ...
      0 0 0 q 0; 0 0 0 -F.epsD mut];
R0 = max(real(eig(Fm / V)));

[s0, ell] = perron(Fm, V);
Phi = @(x) 0.5*(1 + erf(x/sqrt(2)));
Delta = ell * (2*Phi(v/2) - 1);
lam = lyapunov(Fm, V, sigX, thX, 8000);
fprintf('At the estimate: R0 = %.2f, s0 = %.3f, ell = %.3f, v = %.3f, Delta = %.3f\n', ...
        R0, s0, ell, v, Delta);
fprintf('  T_s = %.3f, T_p = %.3f, top Lyapunov exponent = %.3f per week\n', ...
        s0 + Delta, s0 - Delta, lam);

% transmission scaled down: F -> f F gives R0 -> f R0
fprintf('\n   R0       s0      T_s      T_p   Lyapunov\n');
for Rt = [1.4 1.2 1.1 1.0 0.9 0.8]
    f = Rt / R0;
    [s, l] = perron(f*Fm, V);
    D = l * (2*Phi(v/2) - 1);
    fprintf('  %.1f  %+.4f  %+.4f  %+.4f  %+.4f\n', Rt, s, s + D, s - D, ...
            lyapunov(f*Fm, V, sigX, thX, 8000));
end

% revision: exact values of R0 at which the sufficient conditions change
% sign (Delta scales with transmission through ell), and the Lyapunov
% exponent on a finer grid around R0 = 1
Tfun = @(Rt, sgn) tfun(Rt/R0*Fm, V, v, Phi, sgn);
Rs = fzero(@(Rt) Tfun(Rt, +1), [0.05 1]);
Rp = fzero(@(Rt) Tfun(Rt, -1), [1 5]);
fprintf('\nExtinction condition T_s < 0 holds for R0 < %.3f\n', Rs);
fprintf('Persistence condition T_p > 0 holds for R0 > %.3f\n', Rp);
Rg = 0.95:0.01:1.05;  lg = zeros(size(Rg));
for i = 1:numel(Rg)
    lg(i) = lyapunov(Rg(i)/R0*Fm, V, sigX, thX, 20000);
end
k = find(lg(1:end-1) < 0 & lg(2:end) >= 0, 1);
if isempty(k)
    fprintf('Lyapunov exponent does not change sign on [0.95, 1.05]\n');
else
    Rl = Rg(k) - lg(k)*(Rg(k+1) - Rg(k))/(lg(k+1) - lg(k));
    fprintf('Top Lyapunov exponent changes sign at R0 = %.3f (20000 weeks per point)\n', Rl);
end
end

function T = tfun(Fs, V, v, Phi, sgn)
    [s, l] = perron(Fs, V);
    T = s + sgn * l * (2*Phi(v/2) - 1);
end

function [s0, ell] = perron(Fm, V)
    % leading eigenvalue of F - V and the constant ell of the extinction
    % theorem, from the positive left eigenvector d of F - V
    A = Fm - V;
    [W, L] = eig(A');
    [s0, i] = max(real(diag(L)));
    d = abs(real(W(:, i)));  d = d / max(d);
    dF = d' * Fm;
    ell = max([dF(2)/d(2), dF(3)/d(3), dF(5)/d(5)]);
end

function lam = lyapunov(Fm, V, sigX, thX, T)
    % top Lyapunov exponent of dz/dt = (Z F - V) z, with Z = exp(X - v^2/2)
    % and X an Ornstein-Uhlenbeck process, by simulation with renormalisation
    v = sigX / sqrt(2*thX);  dt = 1/14;  n = round(T/dt);
    ex = exp(-thX*dt);  sd = sigX*sqrt((1 - ex^2)/(2*thX));
    z = ones(5,1)/5;  X = v*randn;  acc = 0;
    for i = 1:n
        Z = exp(X - v^2/2);
        z = z + dt*((Z*Fm - V)*z);
        s = sum(z);  acc = acc + log(s);  z = z / s;
        X = X*ex + sd*randn;
    end
    lam = acc / T;
end
