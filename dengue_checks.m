%% =====================================================================
%  Numerical accuracy of the integration scheme (Supplementary Section S4)
%  Run by typing  dengue_checks  in the Command Window.
%
%  1. Integrates the deterministic skeleton at the estimate, 2010-2023, with
%     the semi-implicit scheme at steps of 1, 1/2 and 1/4 day, and with ode15s
%     at tight tolerances as reference; prints the relative differences in
%     monthly and annual reported incidence (Supplementary Table S2).
%  2. Fits K, pi, the seasonal amplitude and phase, and lambda_0 of the
%     continuous model to the trajectory of the daily-step model, to measure
%     how much the discretisation shifts the estimates.
%  File needed: thailand_monthly_dengue_2010_2025.csv, final_estimates.csv
%% =====================================================================
function dengue_checks()
clc;
D = readtable('thailand_monthly_dengue_2010_2025.csv');
D.month_start = datetime(D.month_start);
D = D(D.month_start <= datetime(2023,12,1), :);
nd = eomday(year(D.month_start), month(D.month_start))';
bounds = [0, cumsum(nd)] / 7;

F = struct('N',71160187,'mu',0.0002512,'g',1.1864,'xi',0.55,'th',1.0938, ...
    'psi',1.4,'sig',0.055,'vphi',1.638,'chi',0.62,'rho',0.0192,'eta',0.8, ...
    'phiD',2.87,'bH',0.375,'bD',0.375,'tau',21.12362,'alpha',0.56392, ...
    'muA',1.41218,'muD',0.21,'epsD',0.7,'prep',0.132);
E = readtable('final_estimates.csv');  E = sortrows(E, 'loglik_pen', 'descend');
p = struct('K', E.Khab(1), 'pi', E.piD(1), 'amp', E.amp(1), 'ph', E.phase(1), 'lam0', E.lam0(1));

% ---- 1. convergence of the scheme
ref = continuous_run(p, F, bounds);
fprintf('Step          monthly median  monthly max  annual max\n');
for nsub = [1 2 4]
    s = scheme_run(p, F, nd, nsub);
    rel = abs(s - ref) ./ ref;
    ann = abs(sum(reshape(s,12,[]),1) - sum(reshape(ref,12,[]),1)) ./ sum(reshape(ref,12,[]),1);
    fprintf('1/%d day       %6.2f%%        %6.2f%%      %6.2f%%\n', nsub, ...
            100*median(rel), 100*max(rel), 100*max(ann));
end

% ---- 2. continuous-model parameters that reproduce the daily-step model
target = scheme_run(p, F, nd, 1);
v0 = [log(p.K), log(p.pi/(1-p.pi)), log(p.amp/(1-p.amp)), p.ph, log(p.lam0)];
obj = @(v) mean((log(continuous_run(unpack(v), F, bounds)) - log(target)).^2);
opts = optimset('MaxIter', 400, 'MaxFunEvals', 800, 'TolX', 1e-4, 'TolFun', 1e-8, 'Display', 'off');
fprintf('\nrms log difference at the same parameters: %.3f\n', sqrt(obj(v0)));
[v, fv] = fminsearch(obj, v0, opts);
q = unpack(v);
fprintf('after refitting the continuous model: rms log difference %.4f\n', sqrt(fv));
fprintf('  K %.4f (%.4f)  pi %.3f (%.3f)  amplitude %.3f (%.3f)  phase %.3f (%.3f)  lambda0 %.4f (%.4f)\n', ...
        q.K, p.K, q.pi, p.pi, q.amp, p.amp, q.ph, p.ph, q.lam0, p.lam0);
end

function q = unpack(v)
    q = struct('K', exp(v(1)), 'pi', 1/(1+exp(-v(2))), 'amp', 1/(1+exp(-v(3))), ...
               'ph', v(4), 'lam0', exp(v(5)));
end

function x0 = initial(p, F)
    % analytic initial state (equation for the initial state in Section 4.2)
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    qE = F.g*(F.xi*F.th/p3 + (1-F.xi)*F.psi/p4*(1-F.sig+F.sig*F.vphi/p5));
    lam = p.lam0;  sn = mu/(lam+mu);
    e = lam*sn / (p2 - F.chi*lam*F.rho*(1-p.pi)*qE/(p7*(F.chi*lam+mu)));
    iha = F.xi*F.g*e/p3;  ihs = (1-F.xi)*F.g*e/p4;  h = F.sig*F.psi*ihs/p5;
    Q = qE*e;  r1 = (1-p.pi)*Q/p7;  r2 = p.pi*Q/mu;  sh = F.rho*r1/(F.chi*lam+mu);
    mut = F.muD;  q = F.epsD + mut;  Rv = F.alpha*F.tau/((F.alpha+F.muA)*mut);
    ad = p.K*(F.alpha+F.muA)/F.muA*(Rv-1);  m0 = F.alpha*ad/mut;
    lD = F.phiD*F.bD*(F.eta*iha + ihs);
    sd = m0/(1 + lD/q + F.epsD*lD/(q*mut));  ed = lD*sd/q;  idd = F.epsD*ed/mut;
    x0 = [sn; sh; e; iha; ihs; h; r1; r2; ad; sd; ed; idd];
end

function dx = rhs(t, x, p, F)
    sn=x(1); sh=x(2); e=x(3); iha=x(4); ihs=x(5); h=x(6); r1=x(7); r2=x(8);
    ad=x(9); sd=x(10); ed=x(11); idd=x(12);
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    mut = F.muD;  q = F.epsD + mut;  Ty = 365.25/7;
    phi = F.phiD*(1 + p.amp*cos(p.ph)*cos(2*pi*t/Ty) + p.amp*sin(p.ph)*sin(2*pi*t/Ty));
    lH = phi*F.bH*idd;  lD = phi*F.bD*(F.eta*iha + ihs);
    Q = F.th*iha + (1-F.sig)*F.psi*ihs + F.vphi*h;  ndv = sd + ed + idd;
    dx = [mu - lH*sn - mu*sn; F.rho*r1 - F.chi*lH*sh - mu*sh; lH*(sn + F.chi*sh) - p2*e;
          F.xi*F.g*e - p3*iha; (1-F.xi)*F.g*e - p4*ihs; F.sig*F.psi*ihs - p5*h;
          (1-p.pi)*Q - p7*r1; p.pi*Q - mu*r2;
          F.tau*ndv - F.muA*(1 + ad/p.K)*ad - F.alpha*ad; F.alpha*ad - lD*sd - mut*sd;
          lD*sd - q*ed; F.epsD*ed - mut*idd;
          F.N*(1-F.xi)*F.g*e];                       % cumulative clinically apparent infections
end

function c = continuous_run(p, F, bounds)
    % monthly reported incidence of the continuous model (ode15s, tight tolerances)
    opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-13);
    [~, X] = ode15s(@(t,x) rhs(t, x, p, F), bounds, [initial(p, F); 0], opts);
    c = diff(X(:,13))' * F.prep;
end

function c = scheme_run(p, F, nd, nsub)
    % monthly reported incidence with the semi-implicit scheme, step 1/(7 nsub) week
    x = initial(p, F);  t = 0;  dt = 1/(7*nsub);  c = zeros(1, numel(nd));
    mu = F.mu; p2 = F.g+mu; p3 = F.th+mu; p4 = F.psi+mu; p5 = F.vphi+mu; p7 = F.rho+mu;
    mut = F.muD;  q = F.epsD + mut;  Ty = 365.25/7;
    for m = 1:numel(nd)
        C = 0;
        for k = 1:nd(m)*nsub
            sn=x(1); sh=x(2); e=x(3); iha=x(4); ihs=x(5); h=x(6); r1=x(7); r2=x(8);
            ad=x(9); sd=x(10); ed=x(11); idd=x(12);
            phi = F.phiD*(1 + p.amp*cos(p.ph)*cos(2*pi*t/Ty) + p.amp*sin(p.ph)*sin(2*pi*t/Ty));
            lH = phi*F.bH*idd;  lD = phi*F.bD*(F.eta*iha + ihs);
            Q = F.th*iha + (1-F.sig)*F.psi*ihs + F.vphi*h;  ndv = sd + ed + idd;
            C = C + F.N*(1-F.xi)*F.g*e*dt;
            n = [(sn + mu*dt)/(1 + (lH + mu)*dt); (sh + F.rho*r1*dt)/(1 + (F.chi*lH + mu)*dt);
                 (e + lH*(sn + F.chi*sh)*dt)/(1 + p2*dt); (iha + F.xi*F.g*e*dt)/(1 + p3*dt);
                 (ihs + (1-F.xi)*F.g*e*dt)/(1 + p4*dt); (h + F.sig*F.psi*ihs*dt)/(1 + p5*dt);
                 (r1 + (1-p.pi)*Q*dt)/(1 + p7*dt); (r2 + p.pi*Q*dt)/(1 + mu*dt);
                 (ad + F.tau*ndv*dt)/(1 + (F.alpha + F.muA*(1 + ad/p.K))*dt);
                 (sd + F.alpha*ad*dt)/(1 + (lD + mut)*dt); (ed + lD*sd*dt)/(1 + q*dt);
                 (idd + F.epsD*ed*dt)/(1 + mut*dt)];
            n(1:8) = n(1:8) / sum(n(1:8));
            x = n;  t = t + dt;
        end
        c(m) = C * F.prep;
    end
end
