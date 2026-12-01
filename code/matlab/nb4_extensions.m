%% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
clear; close all;
figopts = {'Color','w'};
if ~isMATLABReleaseOlderThan('R2025a'), figopts = [figopts, {'Theme','light'}]; end

%% Section 10.2: realised ARL0 and delay under three noise models, Gaussian CUSUM vs. conformal e-detector ----
% ---- Section 10.2: realised ARL0 and delay under three noise models, Gaussian CUSUM vs. conformal e-detector ----
rng(100);
gamma = 1000; R = 300; Tcap = 60000; ncal = 500; d = 1; epsg = 0.1:0.2:0.9;
sieg = @(Dl, b) (exp(-2*Dl.*b) + 2*Dl.*b - 1)./(2*Dl.^2);                   % Siegmund's approximation (Part 1)
hC = fzero(@(h) sieg(-d/2, h/d + 1.166) - gamma, [0.5 30]);                 % CUSUM threshold for ARL0 = gamma if the noise is Gaussian
noises = {'Gaussian', 'Student-t (3 dof)', 'centred exponential'};          % all with unit variance
gen = {@(n) randn(n, 1), @(n) randn(n, 1)./sqrt(sum(randn(n, 3).^2, 2)/3)/sqrt(3), @(n) -log(rand(n, 1)) - 1};
ARL0 = zeros(3, 2); CENS0 = ARL0; ADD1 = ARL0; CENS1 = ARL0;                % rows: noise model; columns: [CUSUM, e-detector]
for k = 1:3
    C = gen{k}(ncal); med = median(C); sa = sort(abs(C - med));            % healthy reference set and its nonconformity scores |x - median|
    for scen = 1:2                                                         % 1: healthy (ARL0), 2: mean shift of 1 sigma from t = 1 (delay)
        W = zeros(R, 1); Rn = zeros(R, 1); Tw = nan(R, 1); Te = nan(R, 1); t = 0;
        while (any(isnan(Tw)) || any(isnan(Te))) && t < Tcap
            t = t + 1; x = gen{k}(R); if scen == 2, x = x + d; end
            W = max(0, W + d*x - d^2/2);
            [~, ~, bin] = histcounts(abs(x - med), [-inf; sa; inf]);
            p = (1 + ncal - (bin - 1))/(ncal + 1);                         % conformal p-value: (1 + #{reference scores >= |x - median|})/(n + 1)
            e = mean(epsg.*p.^(epsg - 1), 2);                              % mixture of power betting functions: each has integral 1, so E[e] = 1 under H0
            Rn = (1 + Rn).*e;                                              % Shiryaev-Roberts e-detector
            Tw(isnan(Tw) & W >= hC) = t;  Te(isnan(Te) & Rn >= gamma) = t;
        end
        Tw(isnan(Tw)) = Tcap; Te(isnan(Te)) = Tcap;                        % runs without an alarm count as Tcap (lower bound)
        res = [mean(Tw) mean(Te)]; cn = [mean(Tw == Tcap) mean(Te == Tcap)];
        if scen == 1, ARL0(k, :) = res; CENS0(k, :) = cn; else, ADD1(k, :) = res; CENS1(k, :) = cn; end
    end
end
disp(array2table([ARL0 CENS0], 'RowNames', noises, 'VariableNames', {'ARL0_CUSUM', 'ARL0_edet', 'cens_CUSUM', 'cens_edet'}));
disp(array2table([ADD1 CENS1], 'RowNames', noises, 'VariableNames', {'ADD_CUSUM', 'ADD_edet', 'cens_CUSUM', 'cens_edet'}));
fprintf('Target ARL0 = %d; CUSUM threshold h = %.2f (Siegmund, Gaussian noise).\n', gamma, hC);
figure(figopts{:}, 'Position', [100 100 950 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; bar(ARL0); set(gca, 'YScale', 'log'); yline(gamma, 'k--', 'target'); xticklabels(noises); ylabel('realised ARL_0 (samples)'); grid on;
legend('Gaussian CUSUM', 'conformal e-detector', 'Location', 'southwest'); title('False-alarm time under three noise models');
nexttile; bar(ADD1); xticklabels(noises); ylabel('ADD for a 1\sigma shift (samples)'); grid on; legend('Gaussian CUSUM', 'conformal e-detector'); title('Delay of the same two detectors'); drawnow;

%% Section 10.3: many sensors -- how many alarms of a periodic review are false? per-sensor rules, e-Bonferroni and e-BH ----
% ---- Section 10.3: many sensors -- how many alarms of a periodic review are false? per-sensor rules, e-Bonferroni and e-BH ----
% review every L samples; E_i = R_L/L (Shiryaev-Roberts e-detector restarted at the start of the window); sensors share a common factor
rng(103);
Ns = 100; L3 = 500; alpha = 0.1; Rw = 400; Gr = 10; Rg = Rw/Gr; m3 = 5; d3 = 1;   % Gr deployments (fresh reference sets) of Rg review windows each
meths = {'per sensor, ARL_0 = 1000 (Part 10)', 'per sensor, E_i \geq 1/\alpha', 'e-Bonferroni', 'e-BH'};
FAL = zeros(3, 4); FAfrac = FAL; FDRm = FAL; FDRse = FAL; POW = FAL; EH = zeros(3, 1);           % rows: noise model, columns: method
for k = 1:3
    for scen = 1:2                                                          % 1: all healthy, 2: m3 of the Ns sensors shift by d3 from a random time in 1..L/2
        shifted = false(Rw, Ns); t0s = ones(Rw, Ns); E = zeros(Rw, Ns); Rmax = E;
        if scen == 2
            for r = 1:Rw, shifted(r, randperm(Ns, m3)) = true; end
            t0s = ceil(rand(Rw, Ns)*L3/2);
        end
        for g = 1:Gr
            rows = (g - 1)*Rg + (1:Rg);
            C = sqrt(0.5)*(gen{k}(ncal) + gen{k}(ncal)); med = median(C); sa = sort(abs(C - med));   % healthy reference set (one per deployment)
            Rn = zeros(Rg, Ns); Rm = Rn;
            for t = 1:L3
                x = sqrt(0.5)*(gen{k}(Rg) + reshape(gen{k}(Rg*Ns), Rg, Ns));       % common factor (one per window and time step) + own noise
                x = x + d3*(shifted(rows, :) & (t >= t0s(rows, :)));
                [~, ~, bin] = histcounts(abs(x(:) - med), [-inf; sa; inf]);
                p = (ncal + 1 - bin + rand(size(bin)))/(ncal + 1);                  % smoothed conformal p-value: exactly uniform(0,1) under H0
                e = reshape(mean(epsg.*p.^(epsg - 1), 2), Rg, Ns);                  % E[e] = 1 exactly
                Rn = (1 + Rn).*e;  Rm = max(Rm, Rn);
            end
            E(rows, :) = Rn/L3;  Rmax(rows, :) = Rm;                                % e-value of each sensor at the end of the window: E[R_L] = L under H0
        end
        F = cell(1, 4);
        F{1} = Rmax >= 1000;  F{2} = E >= 1/alpha;  F{3} = E >= Ns/alpha;
        F{4} = false(Rw, Ns);
        for r = 1:Rw                                                        % e-BH: reject the khat largest e-values, khat = max{k: E_(k) >= Ns/(alpha*k)}
            Es = sort(E(r, :), 'descend'); kk = find(Es >= Ns./(alpha*(1:Ns)), 1, 'last');
            if ~isempty(kk), F{4}(r, :) = E(r, :) >= Es(kk); end
        end
        for im = 1:4
            nfl = sum(F{im}, 2);
            if scen == 1
                FAL(k, im) = mean(nfl);  FAfrac(k, im) = mean(nfl > 0);
            else
                fdp = sum(F{im} & ~shifted, 2)./max(nfl, 1);
                FDRm(k, im) = mean(fdp);  FDRse(k, im) = std(fdp)/sqrt(Rw);  POW(k, im) = mean(sum(F{im} & shifted, 2))/m3;
            end
        end
        if scen == 1, EH(k) = mean(E(:)); end
    end
end
vn = matlab.lang.makeValidName(meths);
fprintf('Review of %d sensors over %d samples, %d windows per case, level alpha = %.1f. Upper bound for the Part 10 rule: N*L/gamma = %.0f false alarms per window.\n', Ns, L3, Rw, alpha, Ns*L3/1000);
disp('Healthy network: mean number of false alarms per review window'); disp(array2table(round(FAL, 3), 'RowNames', noises, 'VariableNames', vn));
disp('Healthy network: fraction of review windows with at least one false alarm'); disp(array2table(round(FAfrac, 3), 'RowNames', noises, 'VariableNames', vn));
disp('5 shifted sensors (1 sigma): false discovery rate'); disp(array2table(round(FDRm, 3), 'RowNames', noises, 'VariableNames', vn));
disp('5 shifted sensors (1 sigma): Monte Carlo standard error of that false discovery rate'); disp(array2table(round(FDRse, 3), 'RowNames', noises, 'VariableNames', vn));
disp('5 shifted sensors (1 sigma): power (fraction of the shifted sensors flagged)'); disp(array2table(round(POW, 3), 'RowNames', noises, 'VariableNames', vn));
fprintf('Healthy sensors: sample mean of E_i = %s (E_i is heavy-tailed, so the sample mean falls below the true mean 1); fraction with E_i >= 1/alpha = %s (must be <= %.1f)\n', ...
        mat2str(round(EH', 3)), mat2str(round(FAL(:, 2)'/Ns, 5)), alpha);
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; bar(max(FAL, 1e-3)); set(gca, 'YScale', 'log'); xticklabels(noises); ylabel('false alarms per review window'); grid on; ylim([1e-3 1e4]);
legend(meths, 'Location', 'northeast', 'FontSize', 7); title(sprintf('%d healthy sensors, %d samples', Ns, L3));
nexttile; mk = {'o', 's', '^', 'd'}; cl = lines(3); hold on;
for k = 1:3, for im = 1:4, plot(FDRm(k, im), POW(k, im), mk{im}, 'Color', cl(k, :), 'MarkerFaceColor', cl(k, :), 'MarkerSize', 7); end, end
xline(alpha, 'k--', '\alpha'); grid on; xlabel('false discovery rate'); ylabel('power'); xlim([0 1]); ylim([0 1.05]); title('5 of 100 sensors shifted');
h = arrayfun(@(im) plot(nan, nan, mk{im}, 'Color', [.3 .3 .3], 'MarkerFaceColor', [.3 .3 .3]), 1:4); h2 = arrayfun(@(k) plot(nan, nan, 's', 'Color', cl(k, :), 'MarkerFaceColor', cl(k, :)), 1:3);
legend([h h2], [meths noises], 'Location', 'southeast', 'FontSize', 7); drawnow;

%% Section 11.2: one d-dimensional vector -- per-sensor rules, residual variance, kernel (MMD), multivariate variance and Hotelling CUSUMs, d = 4, 16, 64 ----
% ---- Section 11.2: one d-dimensional vector -- per-sensor rules, residual variance, kernel (MMD), multivariate variance and Hotelling CUSUMs, d = 4, 16, 64 ----
% Healthy: all d sensors watch one room, x = sqrt(rho)*c + sqrt(1 - rho)*e (each sensor N(0,1), pairwise correlation rho).
% Fault 1 (correlation break): after nu the sensors become independent N(0,1) -- every sensor ALONE still looks healthy.
% Fault 2 (sparse shift): sensor 1 shifts by +1 sigma, the other d - 1 stay healthy.
clearvars -except figopts;
rng(111);
dlist = [4 16 64]; rho = 0.8; R = 400; nu = 1000; Tpost = 1500; Tt = nu + Tpost; m = 10; Mp = 300;
pfaT = 0.05; rv = 1.8;                                                         % PFA of the comparison; variance ratio of the residual detector
fnames = {'correlation break', 'one sensor +1 sigma'};
dnames = {'max of per-sensor mean CUSUMs', 'max of residual variance CUSUMs', 'multidimensional kernel CUSUM (MMD)', 'multivariate variance CUSUM (whitened)', 'Hotelling block-mean CUSUM (whitened)'};
nD = numel(dnames);
ADD = nan(nD, numel(dlist), 2); MISS = ADD;                                    % detector x d x fault
healthy = @(n, d) sqrt(rho)*randn(n, 1) + sqrt(1 - rho)*randn(n, d);
sqd = @(A, B) max(sum(A.^2, 2) + sum(B.^2, 2)' - 2*(A*B'), 0);               % squared distances between rows
for id = 1:numel(dlist)
    d = dlist(id);
    Y = healthy(Mp, d); D2 = sqd(Y, Y); bw2 = median(D2(triu(true(Mp), 1)));  % healthy pool and median-heuristic bandwidth
    cyy = (sum(exp(-D2/(2*bw2)), 'all') - Mp)/(Mp*(Mp - 1));
    Xf = randn(2000, d); mmdf = (sum(exp(-sqd(Xf, Xf)/(2*bw2)), 'all') - 2000)/(2000*1999) - 2*mean(exp(-sqd(Xf, Y)/(2*bw2)), 'all') + cyy;
    kd = 0.5*mmdf;                                                             % kernel CUSUM drift: half the MMD^2 of the correlation break (as in Part 6)
    sres = sqrt((1 - rho)*(1 + 1/(d - 1)));                                    % healthy std of x_i minus the mean of the others
    st = rng; Rc = chol(cov(healthy(5000, d))); rng(st);                       % healthy covariance ESTIMATED from 5000 vectors (random state restored); whitening z = x / Rc
    for f = 1:2
        Wp = zeros(R, d); Wm = Wp; Wv = Wp; Wk = zeros(R, 1); Ww = Wk; Wh = Wk; B = zeros(R, m, d); Mrun = -inf(R, nD); Mx = zeros(R, Tt, nD, 'single');
        for t = 1:Tt
            x = healthy(R, d);
            if t > nu
                if f == 1, x = randn(R, d); else, x(:, 1) = x(:, 1) + 1; end
            end
            Wp = max(0, Wp + x - 0.5); Wm = max(0, Wm - x - 0.5);               % two-sided mean CUSUM per sensor (|delta| = 1)
            r = (x - (sum(x, 2) - x)/(d - 1))/sres;                            % residual of each sensor against the mean of the others
            Wv = max(0, Wv - log(rv) + (1 - 1/rv^2)*r.^2/2);                    % variance-increase CUSUM on the residual (as Part 8)
            zw = x/Rc;                                                         % whitened vector: healthy covariance = identity
            Ww = max(0, Ww - d/2*log(rv) + (1 - 1/rv)*sum(zw.^2, 2)/2);         % multivariate variance CUSUM: Gaussian LLR for covariance -> rv x covariance
            k = mod(t - 1, m) + 1; B(:, k, :) = reshape(x, R, 1, d);
            if k == m                                                          % block complete: MMD^2 of the block against the pool
                Xb = reshape(B, R*m, d); win = zeros(R, 1);
                for a = 1:m-1, for b = a+1:m
                    win = win + exp(-sum((squeeze(B(:, a, :)) - squeeze(B(:, b, :))).^2, 2)/(2*bw2));
                end, end
                win = 2*win/(m*(m - 1));
                crs = mean(reshape(mean(exp(-sqd(Xb, Y)/(2*bw2)), 2), R, m), 2);
                Wk = max(0, Wk + win - 2*crs + cyy - kd);
                T2 = m*sum((squeeze(mean(B, 2))/Rc).^2, 2);                     % Hotelling T^2 of the block mean (chi-square, d dof, when healthy)
                Wh = max(0, Wh + (T2 - d)/sqrt(2*d) - 0.5);                      % CUSUM of the standardised T^2, drift 0.5
            end
            Mrun = max(Mrun, [max(max(Wp, Wm), [], 2), max(Wv, [], 2), Wk, Ww, Wh]);
            Mx(:, t, :) = reshape(Mrun, R, 1, nD);
        end
        for q = 1:nD                                                           % harness of Fig. 1 at one PFA
            Mr = Mx(:, :, q); srt = sort(Mr(:, nu)); h = srt(ceil((1 - pfaT)*R));
            T = sum(Mr < h, 2) + 1; ok = T > nu;
            ADD(q, id, f) = mean(min(T(ok), Tt) - nu); MISS(q, id, f) = mean(T(ok) > Tt);
        end
    end
end
for f = 1:2
    fprintf('\n%s: ADD at PFA = %.2f (samples; runs without an alarm in %d samples counted as %d)\n', fnames{f}, pfaT, Tpost, Tpost);
    disp(array2table(round(ADD(:, :, f), 1), 'RowNames', dnames, 'VariableNames', compose('d_%d', dlist)));
    fprintf('fraction of runs with no alarm:\n');
    disp(array2table(round(MISS(:, :, f), 3), 'RowNames', dnames, 'VariableNames', compose('d_%d', dlist)));
end
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
for f = 1:2
    nexttile; semilogy(dlist, max(ADD(:, :, f), 0.5)', '-o', 'LineWidth', 1.3); yline(Tpost, 'k:', 'horizon'); grid on;
    xticks(dlist); xlabel('number of sensors d'); ylabel('ADD at PFA 0.05 (samples, log)'); title(fnames{f});
    legend(dnames, 'Location', 'best', 'FontSize', 7);
end
drawnow;

%% Section 12.2: how large is the fault? estimate on the neighbour residual vs on the raw reading ----
% ---- Section 12.2: how large is the fault? estimate on the neighbour residual vs on the raw reading ----
% Same 4x4 network and neighbour weights as Section 7.2 (same seed). Sensor 6 gets a bias delta after nu, alone or
% together with a room-wide event of +2 on every sensor. Each signal has its own CUSUM on sensor 6 (tuned to a shift
% of 2, threshold at PFA 0.05). After an alarm at T: change-time estimate nu_hat = last reset of that CUSUM, and the
% maximum-likelihood size estimate = mean of the signal over (nu_hat, T + 50].
clearvars -except figopts;
rng(70);
gx = 4; N = gx^2; [ix, iy] = meshgrid(1:gx, 1:gx); P = [ix(:) iy(:)];
Dm = sqrt((P(:,1) - P(:,1)').^2 + (P(:,2) - P(:,2)').^2); nbm = (Dm == 1);
Lc = chol(exp(-Dm/2), 'lower'); sc = 1.0; rc = 0.95; rs = 0.9; sn = 1; mu = 20 + 0.5*randn(1, N);
Ttr = 8000; c = sc*randn; s = randn(1, N)*Lc'; Xtr = zeros(Ttr, N);
for t = 1:Ttr
    c = rc*c + sqrt(1 - rc^2)*sc*randn;  s = rs*s + sqrt(1 - rs^2)*randn(1, N)*Lc';
    Xtr(t, :) = mu + c + s + sn*randn(1, N);
end
fit = 1:Ttr/2; val = Ttr/2+1:Ttr; Xc = Xtr - mean(Xtr(fit, :)); Wfit = zeros(N);
for i = 1:N
    nb = find(nbm(i, :)); k = nb(end); nb = nb(1:end-1);
    v = (Xc(fit, nb) - Xc(fit, k)) \ (Xc(fit, i) - Xc(fit, k)); Wfit(i, nb) = v; Wfit(i, k) = 1 - sum(v);
end
res = Xtr - Xtr*Wfit'; mres = mean(res(fit, :)); sigr = std(res(val, :)); mraw = mean(Xtr(fit, :)); sigraw = std(Xtr(val, :));
fprintf('Network of Section 7.2 rebuilt: weight sums %.3f-%.3f, residual std of sensor 6 = %.2f, raw std = %.2f\n', ...
        min(sum(Wfit, 2)), max(sum(Wfit, 2)), sigr(6), sigraw(6));
rng(121);
R = 1000; nu = 1000; Tpost = 400; Tt = nu + Tpost; jf = 6; nwin = 50; dlist = [0.5 1 2 3]; evs = [0 2];
dz = 2/sigr(jf); dr = 2/sigraw(jf);
% thresholds from a healthy pass (PFA 0.05 by nu)
c = sc*randn(R, 1); s = randn(R, N)*Lc'; Wr = zeros(R, 1); Wz = Wr; Mr = -inf(R, 1); Mz = Mr;
for t = 1:nu
    c = rc*c + sqrt(1 - rc^2)*sc*randn(R, 1); s = rs*s + sqrt(1 - rs^2)*randn(R, N)*Lc'; X = mu + c + s + sn*randn(R, N);
    Wr = max(0, Wr + dr*(X(:, jf) - mraw(jf))/sigraw(jf) - dr^2/2); Wz = max(0, Wz + dz*((X(:, jf) - X*Wfit(jf, :)') - mres(jf))/sigr(jf) - dz^2/2);
    Mr = max(Mr, Wr); Mz = max(Mz, Wz);
end
sr = sort(Mr); sz = sort(Mz); h = [sr(ceil(0.95*R)) sz(ceil(0.95*R))];
rows = zeros(numel(dlist)*numel(evs), 9); q = 0; EST = cell(numel(dlist), numel(evs), 2);
for ie = 1:numel(evs)
    for idl = 1:numel(dlist)
        dl = dlist(idl); ev = evs(ie); q = q + 1;
        c = sc*randn(R, 1); s = randn(R, N)*Lc'; W = zeros(R, 2); lz = zeros(R, 2); Ta = zeros(R, 2); nuh = zeros(R, 2);
        S = zeros(R, Tt, 2, 'single');                                         % the two signals of sensor 6, in reading units, healthy level removed
        for t = 1:Tt
            c = rc*c + sqrt(1 - rc^2)*sc*randn(R, 1); s = rs*s + sqrt(1 - rs^2)*randn(R, N)*Lc'; X = mu + c + s + sn*randn(R, N);
            if t > nu, X = X + ev; X(:, jf) = X(:, jf) + dl; end
            y = [X(:, jf) - mraw(jf), (X(:, jf) - X*Wfit(jf, :)') - mres(jf)]; S(:, t, :) = reshape(y, R, 1, 2);
            W = max(0, W + [dr dz].*(y./[sigraw(jf) sigr(jf)]) - [dr dz].^2/2);
            lz(W == 0) = t;
            nw = Ta == 0 & W >= h; Ta(nw) = t; nuh(nw) = lz(nw);
        end
        for kd = 1:2
            ok = Ta(:, kd) > nu; e = nan(R, 1);
            for r = find(ok)'
                e(r) = mean(S(r, nuh(r, kd) + 1:min(Ta(r, kd) + nwin, Tt), kd));
            end
            EST{idl, ie, kd} = e(ok);
            if kd == 1, rows(q, [1:4 9]) = [dl ev mean(e(ok)) sqrt(mean((e(ok) - dl).^2)) mean(ok)];
            else, rows(q, 5:8) = [mean(e(ok)) sqrt(mean((e(ok) - dl).^2)) median(abs(nuh(ok, kd) - nu)) mean(ok)]; end
        end
    end
end
fprintf('Thresholds (raw, residual): %.1f %.1f; estimate = mean over (nu_hat, T + %d]\n', h, nwin);
disp(array2table(round(rows, 3), 'VariableNames', {'true_delta', 'room_event', 'raw_mean_estimate', 'raw_RMSE', ...
     'residual_mean_estimate', 'residual_RMSE', 'residual_median_abs_nu_error', 'residual_detected', 'raw_detected'}));
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
for ie = 1:numel(evs)
    nexttile; hold on;
    for kd = 1:2
        mE = cellfun(@mean, EST(:, ie, kd)); sE = cellfun(@std, EST(:, ie, kd));
        errorbar(dlist + 0.04*(kd - 1.5), mE, sE, '-o', 'LineWidth', 1.3, 'MarkerFaceColor', 'auto');
    end
    plot([0 3.3], [0 3.3], 'k:'); grid on; box on; xlim([0 3.3]); xlabel('true fault size \delta'); ylabel('estimate (mean \pm 1 sd)');
    legend('raw reading', 'neighbour residual', 'truth', 'Location', 'northwest');
    if evs(ie) == 0, title('Fault alone'); else, title(sprintf('Fault during a room-wide event of +%d', evs(ie))); end
end
drawnow;

%% Section 13.2: recorded temperatures (Intel Berkeley Lab) with a daily cycle, bias faults injected ----
% ---- Section 13.2: recorded temperatures (Intel Berkeley Lab) with a daily cycle, bias faults injected ----
clearvars -except figopts;
rng(130);
T0 = readtable('../data/intel_temp_5min.csv'); X = table2array(T0(:, 2:end)); [n, N] = size(X); per = 288;   % 288 five-minute samples per day
nfit = 2*per; nstd = 3*per; ev = nstd+1:n; ne = numel(ev);                  % fit weights on days 1-2, residual std on day 3, evaluate on the rest
Xc = X - mean(X(1:nfit, :));  Wf = zeros(N);
for i = 1:N                                                                 % constrained least squares on the other motes (weights sum to 1), as in Part 7
    nb = setdiff(1:N, i); k = nb(end); nb = nb(1:end-1);
    v = (Xc(1:nfit, nb) - Xc(1:nfit, k)) \ (Xc(1:nfit, i) - Xc(1:nfit, k));  Wf(i, nb) = v;  Wf(i, k) = 1 - sum(v);
end
res = X - X*Wf';  mres = mean(res(1:nfit, :)); sigr = std(res(nfit+1:nstd, :));
mraw = mean(X(1:nstd, :));  sigraw = std(X(1:nstd, :));
cyc = @(Y) abs(mean(Y(ev, :).*exp(-2i*pi*(ev')/per), 1))*2;                % amplitude of the 1-per-day component
fprintf('Motes: %d, days: %.1f | raw std per mote (mean): %.2f degC, residual std: %.2f degC\n', N, n/per, mean(sigraw), mean(sigr));
fprintf('Daily-cycle amplitude (mean over motes): raw %.2f degC, residual %.2f degC (reduced by %.0f %%)\n', mean(cyc(X)), mean(cyc(res)), 100*(1 - mean(cyc(res))/mean(cyc(X))));
Zraw = (X(ev, :) - mraw)./sigraw;  Zres = (res(ev, :) - mres)./sigr;
deltas = [1 3];                                                             % injected bias sizes in degC
hgrid = [3 5 8 12 18 25 35 50 70 100 150 250 400 700];  nh = numel(hgrid);
FA = zeros(nh, 2, 2); ADDh = FA; Hz = 200; ntr = 25;                        % dims: threshold, detector (raw, residual), fault size
starts = round(linspace(150, ne - Hz - 5, ntr));
for idl = 1:2
    delta = deltas(idl);
    for dd = 1:2
        if dd == 1, Zs = Zraw; sg = sigraw; else, Zs = Zres; sg = sigr; end
        dv = delta./sg;                                                     % CUSUM tuned to the injected shift in standard-deviation units
        for ih = 1:nh
            h = hgrid(ih); W = zeros(1, N); na = 0;                         % false alarms per day: restart after each alarm, healthy data only
            for t = 1:ne
                W = max(0, W + dv.*Zs(t, :) - dv.^2/2);
                if max(W) >= h, na = na + 1; W = zeros(1, N); end
            end
            FA(ih, dd, idl) = na/(ne/per); dl = [];
            for j = 1:N, for s0 = starts                                    % delay of a bias injected on mote j at time s0, after a 100-sample warm-up
                W = zeros(1, N); got = Hz; bad = false;
                for t = s0-100:s0+Hz
                    z = Zs(t, :); if t > s0, z(j) = z(j) + delta/sg(j); end
                    W = max(0, W + dv.*z - dv.^2/2);
                    if max(W) >= h, if t <= s0, bad = true; else, got = t - s0; end, break; end
                end
                if ~bad, dl(end+1) = got; end %#ok<AGROW>
            end, end
            ADDh(ih, dd, idl) = mean(dl)*5/60;                              % hours (5 minutes per sample)
        end
    end
    fprintf('\nInjected bias = %g degC:\n', delta);
    disp(array2table([hgrid' FA(:, :, idl) ADDh(:, :, idl)], 'VariableNames', {'h', 'FA_per_day_raw', 'FA_per_day_res', 'ADD_hours_raw', 'ADD_hours_res'}));
    % ADD at equal false-alarm rates (interpolated on log scale)
    fa0 = [1 3]; for dd = 1:2, v = FA(:, dd, idl) > 0; [xu, iu] = unique(log(FA(v, dd, idl))); yv = ADDh(v, dd, idl); iad(dd, :) = interp1(xu, yv(iu), log(fa0)); end %#ok<SAGROW>
    fprintf('ADD (hours) at 1 and 3 false alarms per day: raw %.2f %.2f | residual %.2f %.2f\n', iad(1, :), iad(2, :));
end
figure(figopts{:}, 'Position', [100 100 1100 600]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
td = (1:2*per)'; nexttile; plot(td/per, X(td, 1:3)); grid on; xlabel('day'); ylabel('degC'); title('Raw temperatures of 3 motes (daily cycle)'); xlim([0 2]);
nexttile; plot(td/per, res(td, 1:3) - mres(1:3)); grid on; xlabel('day'); ylabel('degC'); title('Neighbour residuals of the same motes'); xlim([0 2]);
for idl = 1:2
    nexttile; v1 = FA(:, 1, idl) > 0; v2 = FA(:, 2, idl) > 0;
    loglog(FA(v1, 1, idl), ADDh(v1, 1, idl), '-o', FA(v2, 2, idl), ADDh(v2, 2, idl), '-s', 'LineWidth', 1.3); grid on;
    xlabel('false alarms per day (healthy test period)'); ylabel('ADD (hours)'); legend('raw CUSUM', 'neighbour-residual CUSUM', 'Location', 'northeast');
    title(sprintf('Injected bias %g degC', deltas(idl)));
end
drawnow;

%% Section 13.3: real battery-death faults in the Intel Lab data -- warning before the reading leaves the physical range ----
% ---- Section 13.3: real battery-death faults in the Intel Lab data -- warning before the reading leaves the physical range ----
clearvars -except figopts;
rng(133);
T0 = readtable('../data/intel_temp_volt_5min_full.csv'); tm = T0.time; if ~isdatetime(tm), tm = datetime(tm); end
Tm = table2array(T0(:, 2:9)); Vm = table2array(T0(:, 10:17)); [n, N] = size(Tm); per = 288; mid = [28 29 3 9 44 41 48 31];
dtm = @(s) datetime(s, 'InputFormat', 'yyyy-MM-dd HH:mm');
ifit = find(tm < dtm('2004-03-03 00:00'));                                  % neighbour weights: healthy days 1-3
istd = find(tm >= dtm('2004-03-03 00:00') & tm < dtm('2004-03-06 00:00'));  % residual offset and std (out of sample): healthy days 4-6
iht  = find(tm >= dtm('2004-03-06 00:00') & tm < dtm('2004-03-16 00:00'));  % healthy test period (false alarms), V > 2.45 V
ifl  = find(tm >= dtm('2004-03-16 00:00') & tm <= dtm('2004-03-28 00:00')); % period in which all 8 motes fail
t50 = zeros(1, N); for i = 1:N, t50(i) = find(Tm(:, i) > 50 & tm >= dtm('2004-03-16 00:00'), 1); end   % first reading above 50 degC
fprintf('Healthy test period: %d samples, %.1f %% missing; lowest voltage %.2f V. Weights fitted on %d samples, %d of them without gaps.\n', ...
        numel(iht), 100*mean(isnan(Tm(iht, :)), 'all'), min(Vm(iht, :), [], 'all'), numel(ifit), sum(all(~isnan(Tm(ifit, :)), 2)));
% neighbour weights for EVERY set of available motes (256 masks): constrained least squares, weights sum to 1, as in Part 7
ifc = ifit(all(~isnan(Tm(ifit, :)), 2));                                    % fit rows without any gap
Xc = Tm(ifc, :) - mean(Tm(ifc, :)); Wall = zeros(N, N, 2^N); m0a = zeros(N, 2^N); sga = ones(N, 2^N);
for i = 1:N
    for mask = 0:2^N - 1
        nb = find(bitget(mask, 1:N)); if bitget(mask, i) || numel(nb) < 2, continue; end
        k = nb(end); nb2 = nb(1:end-1);
        v = (Xc(:, nb2) - Xc(:, k)) \ (Xc(:, i) - Xc(:, k));
        w = zeros(1, N); w(nb2) = v; w(k) = 1 - sum(v);  Wall(i, :, mask + 1) = w;
        r = Tm(:, i) - Tm(:, nb)*w(nb)';  m0a(i, mask + 1) = mean(r(istd), 'omitnan'); sga(i, mask + 1) = std(r(istd), 'omitnan');
    end
end
ib = [ifit; istd]; mraw = mean(Tm(ib, :), 'omitnan'); sigraw = std(Tm(ib, :), 'omitnan'); delta = 3; dvraw = delta./sigraw;   % CUSUM tuned to a 3 degC shift, as in Part 13.2
hgrid = [5 8 12 18 25 35 50 70 100 150 250 400 700 1000 1500 2500 4000 7000 12000]; nh = numel(hgrid); LTg = 28:2:50; capn = 36*12;   % a detection must come at most 36 h before the first 50 degC reading
% ---- zero-gap series of the standardised residual in the healthy test period (no flagging there) ----
Zh = nan(numel(iht), N); Dh = Zh;
for s = 1:numel(iht)
    t = iht(s);
    for i = 1:N
        nbm = ~isnan(Tm(t, :)); nbm(i) = false;
        if isnan(Tm(t, i)) || sum(nbm) < 2, continue; end
        mk = sum(2.^(find(nbm) - 1)) + 1; w = Wall(i, nbm, mk);
        Zh(s, i) = (Tm(t, i) - Tm(t, nbm)*w' - m0a(i, mk))/sga(i, mk); Dh(s, i) = delta/sga(i, mk);
    end
end
Zrawh = (Tm(iht, :) - mraw)./sigraw;
% ---- false alarms per day in the healthy test period ----
days = numel(iht)/per; FAr = zeros(numel(LTg), 1); FAc = zeros(nh, 2); naninw = false;
mx = max(Tm(iht, :), [], 2, 'omitnan');
for il = 1:numel(LTg), FAr(il) = sum(mx(2:end) > LTg(il) & mx(1:end-1) <= LTg(il))/days; end
for ih = 1:nh
    for kd = 1:2
        if kd == 1, Z = Zrawh; DV = repmat(dvraw, numel(iht), 1); else, Z = Zh; DV = Dh; end
        W = zeros(1, N); na = 0;
        for s = 1:numel(iht)
            u = ~isnan(Z(s, :)); W(u) = max(0, W(u) + DV(s, u).*Z(s, u) - DV(s, u).^2/2);
            if max(W) >= hgrid(ih), na = na + 1; W = zeros(1, N); end
        end
        naninw = naninw | any(isnan(W)); FAc(ih, kd) = na/days;
    end
end
% ---- the failure period: first alarm of each mote that comes at most 36 h before its first 50 degC reading ----
LEADr = nan(numel(LTg), N); LEADc = nan(nh, N, 2); TA = nan(nh, N, 2); Rser = nan(nh, numel(ifl), N);
for il = 1:numel(LTg)
    for i = 1:N
        s0 = find(Tm(:, i) > LTg(il) & (1:n)' >= t50(i) - capn & (1:n)' >= ifl(1), 1);
        if ~isempty(s0), LEADr(il, i) = (t50(i) - s0)*5/60; end
    end
end
for ih = 1:nh
    for kd = 1:2
        W = zeros(1, N); flg = false(1, N);
        for s = 1:numel(ifl)
            t = ifl(s); z = nan(1, N); dv = nan(1, N);
            if kd == 1
                z = (Tm(t, :) - mraw)./sigraw; dv = dvraw;
            else
                for i = 1:N                                                 % flagged motes are dropped from the predictors of the others (their own residual is still computed)
                    nbm = ~isnan(Tm(t, :)) & ~flg; nbm(i) = false;
                    if isnan(Tm(t, i)) || sum(nbm) < 2, continue; end
                    mk = sum(2.^(find(nbm) - 1)) + 1; w = Wall(i, nbm, mk);
                    z(i) = (Tm(t, i) - Tm(t, nbm)*w' - m0a(i, mk))/sga(i, mk); dv(i) = delta/sga(i, mk);
                end
                Rser(ih, s, :) = z;
            end
            u = ~isnan(z) & ~flg; dvu = dv(u);
            W(u) = max(0, W(u) + dvu.*z(u) - dvu.^2/2);
            for i = find(W >= hgrid(ih) & ~flg)
                if t >= t50(i) - capn, TA(ih, i, kd) = t; LEADc(ih, i, kd) = (t50(i) - t)*5/60; flg(i) = true; else, W(i) = 0; end
            end
        end
        naninw = naninw | any(isnan(W));
    end
end
medlead = @(L) median(L, 2, 'omitnan'); nmiss = @(L) sum(isnan(L), 2);
disp(array2table([LTg' FAr medlead(LEADr) nmiss(LEADr)], 'VariableNames', {'limit_degC', 'FA_per_day', 'median_lead_h', 'motes_missed'}));
disp(array2table([hgrid' FAc(:, 1) medlead(LEADc(:, :, 1)) nmiss(LEADc(:, :, 1)) FAc(:, 2) medlead(LEADc(:, :, 2)) nmiss(LEADc(:, :, 2))], ...
     'VariableNames', {'h', 'FA_raw', 'lead_raw_h', 'missed_raw', 'FA_res', 'lead_res_h', 'missed_res'}));
fprintf('NaN in any CUSUM statistic: %d\n', naninw);
% voltage reference: first reading below 2.3 V (needs voltage telemetry; no false alarm in the healthy test period)
tv = nan(1, N); for i = 1:N, s0 = find(Vm(:, i) < 2.3 & (1:n)' >= ifl(1), 1); if ~isempty(s0), tv(i) = (t50(i) - s0)*5/60; end, end
fprintf('Voltage < 2.3 V: lead before the first 50 degC reading (hours) per mote: %s | median %.1f\n', mat2str(round(tv, 1)), median(tv, 'omitnan'));
% operating point: the smallest threshold with at most 1 false alarm per week
fa0 = 1/7; ir = find(FAr <= fa0, 1); ic = [find(FAc(:, 1) <= fa0, 1) find(FAc(:, 2) <= fa0, 1)];
assert(~isempty(ir) && numel(ic) == 2, 'no threshold reaches 1 false alarm per week: extend the grids');
fprintf('Operating point (<= 1 false alarm per week): range check limit %d degC | raw CUSUM h = %g | residual CUSUM h = %g\n', LTg(ir), hgrid(ic(1)), hgrid(ic(2)));
tb = table(mid', datestr(tm(t50), 'mm-dd HH:MM'), Vm(sub2ind(size(Vm), t50, 1:N))', LEADr(ir, :)', squeeze(LEADc(ic(1), :, 1))', squeeze(LEADc(ic(2), :, 2))', ...
    'VariableNames', {'mote', 'first_50degC', 'V_at_50degC', 'lead_range_h', 'lead_raw_h', 'lead_res_h'}); disp(tb);
% what the residual alarm looks like: bias or drift? (model choice on the 50 samples after the alarm, as in Part 8)
kk = (1:50)'; Xd = [ones(50, 1) kk - mean(kk)]; pen = @(p) 0.5*p*log(50); lab = strings(1, N);
for i = 1:N
    ta = TA(ic(2), i, 2); if isnan(ta), lab(i) = "no alarm"; continue; end
    zw = squeeze(Rser(ic(2), ta - ifl(1) + 1 + (1:50), i)); zw = zw(:); u = ~isnan(zw);
    if sum(u) < 20, lab(i) = "too few samples"; continue; end
    zw = zw(u); Xu = Xd(u, :); g1 = sum(u)*mean(zw)^2/2 - pen(1); b = Xu\zw; g2 = sum((Xu*b).^2)/2 - pen(2);
    if g1 >= g2, lab(i) = "bias"; else, lab(i) = "drift"; end
end
fprintf('Fault type chosen after the residual alarm: %s\n', strjoin(lab, ', '));
% alarms of the residual CUSUM relative to the first 50 degC reading of ANY mote (contamination check)
tfirst = min(t50); fprintf('Residual alarms before the first mote reaches 50 degC: %d of %d\n', sum(TA(ic(2), :, 2) < tfirst), sum(~isnan(TA(ic(2), :, 2))));
% figure
ex = 8; tt = (find(tm >= dtm('2004-03-22 00:00'), 1):find(tm >= dtm('2004-03-26 00:00'), 1))';
figure(figopts{:}, 'Position', [100 100 1150 600]);
tiledlayout(2, 2, 'TileSpacing', 'compact');
nexttile; yyaxis left; plot(tm(tt), min(Tm(tt, ex), 60), 'LineWidth', 1.2); ylabel('temperature (degC, cut at 60)'); ylim([10 62]); yyaxis right; plot(tm(tt), Vm(tt, ex), 'LineWidth', 1); ylabel('voltage (V)'); hold on;
tal = [TA(ic(1), ex, 1) TA(ic(2), ex, 2)]; cl = {[0.8 0 0.2], [0.5 0 0.7]};
for q = 1:2, if ~isnan(tal(q)), xline(tm(tal(q)), '--', 'Color', cl{q}, 'LineWidth', 1.3); end, end
irx = find(Tm(tt, ex) > LTg(ir), 1); if ~isempty(irx), xline(tm(tt(irx)), ':', 'Color', [0.2 0.6 0.2], 'LineWidth', 1.3); end
grid on; title(sprintf('Mote %d: raw CUSUM (red), residual CUSUM (purple), range check %d degC (green)', mid(ex), LTg(ir)), 'FontSize', 8);
nexttile; zz = squeeze(Rser(ic(2), :, ex)); plot(tm(ifl), zz, 'LineWidth', 1); grid on; ylabel('standardised residual'); title(sprintf('Neighbour residual of mote %d (flagged motes dropped)', mid(ex))); xlim([tm(tt(1)) tm(tt(end))]);
nexttile; hold on; v1 = FAc(:, 1) > 0; v2 = FAc(:, 2) > 0; v0 = FAr > 0;
semilogx(FAr(v0), medlead(LEADr(v0, :)), '-^', 'LineWidth', 1.2); semilogx(FAc(v1, 1), medlead(LEADc(v1, :, 1)), '-o', 'LineWidth', 1.2); semilogx(FAc(v2, 2), medlead(LEADc(v2, :, 2)), '-s', 'LineWidth', 1.2);
yline(median(tv, 'omitnan'), 'k--', 'voltage < 2.3 V (needs voltage telemetry)'); set(gca, 'XScale', 'log'); grid on;
xlabel('false alarms per day (healthy test period)'); ylabel('median lead time (hours)'); legend('range check', 'raw CUSUM', 'residual CUSUM', 'Location', 'best'); title('Warning before the first 50 degC reading');
nexttile; bar(categorical(string(mid)), [LEADr(ir, :)' squeeze(LEADc(ic(1), :, 1))' squeeze(LEADc(ic(2), :, 2))' tv']); grid on; ylabel('lead time (hours)'); xlabel('mote');
legend('range check', 'raw CUSUM', 'residual CUSUM', 'voltage < 2.3 V', 'Location', 'best'); title('Lead time per mote at <= 1 false alarm per week'); drawnow;

%% Section 13.4: check -- what drives each residual alarm of Section 13.3? ----
% ---- Section 13.4: check -- what drives each residual alarm of Section 13.3? ----
% (a) are alarms that come more than 36 h before a mote's 50 degC reading silently discarded?  (b) is each counted alarm caused by
% the mote's own reading or by its neighbours?  Decomposition of the residual (before standardising, constant omitted):
% own = (T_i - base_i)/sigma, neighbour j = -w_j (T_j - base_j)/sigma, base = mean over the healthy days 4-6.
clearvars -except figopts;
T0 = readtable('../data/intel_temp_volt_5min_full.csv'); tm = T0.time; if ~isdatetime(tm), tm = datetime(tm); end
Tm = table2array(T0(:, 2:9)); [n, N] = size(Tm); mid = [28 29 3 9 44 41 48 31];
dtm = @(s) datetime(s, 'InputFormat', 'yyyy-MM-dd HH:mm');
ifit = find(tm < dtm('2004-03-03 00:00')); istd = find(tm >= dtm('2004-03-03 00:00') & tm < dtm('2004-03-06 00:00'));
ifl = find(tm >= dtm('2004-03-16 00:00') & tm <= dtm('2004-03-28 00:00'));
t50 = zeros(1, N); for i = 1:N, t50(i) = find(Tm(:, i) > 50 & tm >= dtm('2004-03-16 00:00'), 1); end
ifc = ifit(all(~isnan(Tm(ifit, :)), 2)); Xc = Tm(ifc, :) - mean(Tm(ifc, :)); Wall = zeros(N, N, 2^N); m0a = zeros(N, 2^N); sga = ones(N, 2^N);
for i = 1:N                                                                 % same weights as Section 13.3
    for mask = 0:2^N - 1
        nb = find(bitget(mask, 1:N)); if bitget(mask, i) || numel(nb) < 2, continue; end
        k = nb(end); nb2 = nb(1:end-1); v = (Xc(:, nb2) - Xc(:, k)) \ (Xc(:, i) - Xc(:, k));
        w = zeros(1, N); w(nb2) = v; w(k) = 1 - sum(v); Wall(i, :, mask + 1) = w;
        r = Tm(:, i) - Tm(:, nb)*w(nb)'; m0a(i, mask + 1) = mean(r(istd), 'omitnan'); sga(i, mask + 1) = std(r(istd), 'omitnan');
    end
end
delta = 3; h = 700; capn = 36*12;                                           % operating point of Section 13.3 (<= 1 false alarm per week)
W = zeros(1, N); flg = false(1, N); TA = nan(1, N); nreset = zeros(1, N);
for s = 1:numel(ifl)
    t = ifl(s); z = nan(1, N); dv = nan(1, N);
    for i = 1:N
        nbm = ~isnan(Tm(t, :)) & ~flg; nbm(i) = false; if isnan(Tm(t, i)) || sum(nbm) < 2, continue; end
        mk = sum(2.^(find(nbm) - 1)) + 1; w = Wall(i, nbm, mk);
        z(i) = (Tm(t, i) - Tm(t, nbm)*w' - m0a(i, mk))/sga(i, mk); dv(i) = delta/sga(i, mk);
    end
    u = ~isnan(z) & ~flg; W(u) = max(0, W(u) + dv(u).*z(u) - dv(u).^2/2);
    for i = find(W >= h & ~flg)
        if t >= t50(i) - capn, TA(i) = t; flg(i) = true; else, W(i) = 0; nreset(i) = nreset(i) + 1; end
    end
end
fprintf('(a) Residual alarms discarded for coming more than 36 h early (uncounted false alarms, 16-28 March): %d\n', sum(nreset));
base = mean(Tm(istd, :), 'omitnan'); rows = find(~isnan(TA)); D = zeros(numel(rows), 4); top = strings(numel(rows), 1);
for q = 1:numel(rows)
    i = rows(q); ta = TA(i); flgAt = ~isnan(TA) & TA < ta; own = 0; nbc = zeros(1, N); cnt = 0;
    for t = (ta - 72):ta                                                    % the 6 hours before the alarm
        nbm = ~isnan(Tm(t, :)) & ~flgAt; nbm(i) = false; if isnan(Tm(t, i)) || sum(nbm) < 2, continue; end
        mk = sum(2.^(find(nbm) - 1)) + 1; w = Wall(i, :, mk); sg = sga(i, mk); d = Tm(t, :) - base; d(~nbm) = 0;
        own = own + (Tm(t, i) - base(i))/sg; nbc = nbc - w.*d/sg; cnt = cnt + 1;
    end
    own = own/cnt; nbc = nbc/cnt; [~, j] = max(abs(nbc));
    D(q, :) = [mid(i), (t50(i) - ta)*5/60, own, sum(nbc)]; top(q) = sprintf('mote %d (%+.2f)', mid(j), nbc(j));
end
disp('(b) Mean over the 6 h before each residual alarm (standardised units):');
disp(table(D(:, 1), round(D(:, 2), 1), round(D(:, 3), 2), round(D(:, 4), 2), top, 'VariableNames', {'mote', 'lead_h', 'own_term', 'neighbour_terms', 'largest_neighbour'}));
own_driven = D(:, 3) > D(:, 4);
fprintf('Alarms where the mote''s own term is larger than the neighbour terms: %d of %d; their median lead %.1f h\n', sum(own_driven), numel(rows), median(D(own_driven, 2)));
L8 = -inf(1, N); L8(rows) = D(:, 2); L8 = sort(L8); fprintf('Median lead over all 8 motes, a missed mote counted as the worst: %.1f h\n', (L8(4) + L8(5))/2);

%% Section 13.5: neighbour weights that adapt but freeze when a mote looks faulty ----
% ---- Section 13.5: neighbour weights that adapt but freeze when a mote looks faulty ----
% Three versions of the residual CUSUM of Section 13.3, run from 6 March to 28 March:
%   fixed  : the weights of 13.3 (fitted 28 Feb-2 Mar), never updated   -> must reproduce 13.3
%   adapt  : every midnight, refit the weights on the a days before the last b days, and offsets/spreads on the last b days
%   freeze : the same refit, but only on samples where no mote was suspicious (CUSUM >= h/4); if less than one
%            day of clean samples is left, the old weights are kept (frozen)
% Two window settings are run: (a, b) = (2, 1) days and (3, 3) days (the lengths used by the fixed fit).
% False alarms are counted on the healthy days 6-15 March, lead times on 16-28 March, exactly as in 13.3.
clearvars -except figopts;
T0 = readtable('../data/intel_temp_volt_5min_full.csv'); tm = T0.time; if ~isdatetime(tm), tm = datetime(tm); end
Tm = table2array(T0(:, 2:9)); [n, N] = size(Tm); per = 288; mid = [28 29 3 9 44 41 48 31];
dtm = @(s) datetime(s, 'InputFormat', 'yyyy-MM-dd HH:mm');
ifit = find(tm < dtm('2004-03-03 00:00')); istd = find(tm >= dtm('2004-03-03 00:00') & tm < dtm('2004-03-06 00:00'));
t6 = find(tm >= dtm('2004-03-06 00:00'), 1); t16 = find(tm >= dtm('2004-03-16 00:00'), 1); tend = find(tm <= dtm('2004-03-28 00:00'), 1, 'last');
t50 = zeros(1, N); for i = 1:N, t50(i) = find(Tm(:, i) > 50 & tm >= dtm('2004-03-16 00:00'), 1); end
delta = 3; capn = 36*12; days = (t16 - t6)/per; frac_s = 0.25;
hgrid = [5 8 12 18 25 35 50 70 100 150 250 400 700 1000 1500 2500 4000 7000 12000]; nh = numel(hgrid);
ismid = [false; diff(day(tm)) ~= 0];                                        % first sample of each day
mode = [1 2 3 2 3]; wa = [0 2 2 3 3]; wb = [0 1 1 3 3]; nv = numel(mode);
vn = {'fixed', 'adapt_2_1', 'freeze_2_1', 'adapt_3_3', 'freeze_3_3'}; FA = zeros(nh, nv); LEAD = nan(nh, N, nv); NFROZ = zeros(nh, nv);
for iv = 1:nv
    for ih = 1:nh
        h = hgrid(ih);
        [Wall, m0a, sga] = deal(zeros(N, N, 2^N), zeros(N, 2^N), ones(N, 2^N));
        rowsW = ifit; rowsS = istd; clean = true(n, 1); doFit = true; nfr = 0;
        W = zeros(1, N); flg = false(1, N); na = 0;
        for t = t6:tend
            if t == t16, W = zeros(1, N); flg = false(1, N); end
            if t > t6 && ismid(t) && mode(iv) > 1                                 % midnight refit (adaptive versions)
                rowsW = (t - (wa(iv) + wb(iv))*per:t - wb(iv)*per - 1)'; rowsS = (t - wb(iv)*per:t - 1)';
                if mode(iv) == 3, rowsW = rowsW(clean(rowsW)); rowsS = rowsS(clean(rowsS)); end
                doFit = numel(rowsW) >= per && numel(rowsS) >= wb(iv)*per/2;
                if ~doFit, nfr = nfr + 1; end
            end
            if doFit                                                        % constrained least squares for every mask (as 13.3)
                ifc = rowsW(all(~isnan(Tm(rowsW, :)), 2));
                if numel(ifc) >= 50
                    Xc = Tm(ifc, :) - mean(Tm(ifc, :));
                    for i = 1:N
                        for mask = 0:2^N - 1
                            nb = find(bitget(mask, 1:N)); if bitget(mask, i) || numel(nb) < 2, continue; end
                            k = nb(end); nb2 = nb(1:end-1); v = (Xc(:, nb2) - Xc(:, k)) \ (Xc(:, i) - Xc(:, k));
                            w = zeros(1, N); w(nb2) = v; w(k) = 1 - sum(v); Wall(i, :, mask + 1) = w;
                            r = Tm(rowsS, i) - Tm(rowsS, nb)*w(nb)'; m0a(i, mask + 1) = mean(r, 'omitnan'); sga(i, mask + 1) = std(r, 'omitnan');
                        end
                    end
                else
                    nfr = nfr + 1;
                end
                doFit = false;
            end
            z = nan(1, N); dv = nan(1, N);
            for i = 1:N
                nbm = ~isnan(Tm(t, :)) & ~flg; nbm(i) = false; if isnan(Tm(t, i)) || sum(nbm) < 2, continue; end
                mk = sum(2.^(find(nbm) - 1)) + 1; w = Wall(i, nbm, mk);
                z(i) = (Tm(t, i) - Tm(t, nbm)*w' - m0a(i, mk))/sga(i, mk); dv(i) = delta/sga(i, mk);
            end
            u = ~isnan(z) & ~flg; W(u) = max(0, W(u) + dv(u).*z(u) - dv(u).^2/2);
            clean(t) = ~any(W >= frac_s*h);                                 % suspicion: some mote is a quarter of the way to an alarm
            if t < t16                                                      % healthy days: count false alarms, restart after each
                if max(W) >= h, na = na + 1; W = zeros(1, N); end
            else                                                            % failure days: as in 13.3
                for i = find(W >= h & ~flg)
                    if t >= t50(i) - capn, LEAD(ih, i, iv) = (t50(i) - t)*5/60; flg(i) = true; else, W(i) = 0; end
                end
            end
        end
        FA(ih, iv) = na/days; NFROZ(ih, iv) = nfr;
    end
end
ic = arrayfun(@(iv) find(FA(:, iv) <= 1/7, 1), 1:nv);
T8 = zeros(nv, 6);
for iv = 1:nv
    L = LEAD(ic(iv), :, iv); L8 = L; L8(isnan(L8)) = -inf; L8 = sort(L8);
    T8(iv, :) = [hgrid(ic(iv)) FA(ic(iv), iv) median(L, 'omitnan') (L8(4) + L8(5))/2 sum(~isnan(L)) NFROZ(ic(iv), iv)];
end
disp('Operating point (<= 1 false alarm per week on 6-15 March):');
disp(array2table(round(T8, 2), 'RowNames', vn, 'VariableNames', {'h', 'FA_per_day', 'median_lead_detected_h', 'median_lead_all8_h', 'motes_detected', 'refits_frozen'}));
disp('Lead time per mote at that operating point (hours; NaN = missed):');
disp(array2table([mid' round(squeeze(LEAD(sub2ind([nh N nv], repmat(ic, N, 1), repmat((1:N)', 1, nv), repmat(1:nv, N, 1)))), 1)], ...
     'VariableNames', [{'mote'}, vn]));
disp('False alarms per day on the healthy days, by threshold:');
disp(array2table([hgrid' round(FA, 2)], 'VariableNames', [{'h'}, vn]));
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; hold on; for iv = 1:nv, v = FA(:, iv) > 0; semilogx(FA(v, iv), median(LEAD(v, :, iv), 2, 'omitnan'), '-o', 'LineWidth', 1.2); end
set(gca, 'XScale', 'log'); grid on; xlabel('false alarms per day (6-15 March)'); ylabel('median lead, detected motes (h)'); legend(strrep(vn, '_', ' '), 'Location', 'best'); title('Weights: fixed, adaptive, adaptive + freeze');
nexttile; bar(categorical(string(mid)), squeeze(LEAD(sub2ind([nh N nv], repmat(ic, N, 1), repmat((1:N)', 1, nv), repmat(1:nv, N, 1))))); grid on;
ylabel('lead time (h)'); xlabel('mote'); legend(strrep(vn, '_', ' '), 'Location', 'best'); title('Lead per mote at <= 1 false alarm per week'); drawnow;

%% Section 13.6: the other single-sensor methods on real data, with injected faults ----
% ---- Section 13.6: the other single-sensor methods on real data, with injected faults ----
% Complete rows (all 8 motes present) of the healthy part: weights on 28 Feb-2 Mar, offsets/spreads on 3-5 Mar,
% healthy test days 6-15 Mar. Every threshold is the smallest with at most 1 false alarm per day on the test days
% (each detector is restarted after every alarm, as in 13.2-13.3). A fault is injected on
% one mote at 20 start times x 8 motes; delay in hours, a run alarming before the fault is dropped, no alarm in 24 h = miss.
clearvars -except figopts;
rng(136);
T0 = readtable('../data/intel_temp_volt_5min_full.csv'); tm = T0.time; if ~isdatetime(tm), tm = datetime(tm); end
Tm = table2array(T0(:, 2:9)); N = 8; per = 288; mid = [28 29 3 9 44 41 48 31];
dtm = @(s) datetime(s, 'InputFormat', 'yyyy-MM-dd HH:mm');
keep = all(~isnan(Tm), 2) & tm < dtm('2004-03-16 00:00'); X = Tm(keep, :); tt = tm(keep);
iF = find(tt < dtm('2004-03-03 00:00')); iS = find(tt >= dtm('2004-03-03 00:00') & tt < dtm('2004-03-06 00:00')); iE = find(tt >= dtm('2004-03-06 00:00'));
Xc = X(iF, :) - mean(X(iF, :)); Wf = zeros(N);
for i = 1:N, nb = setdiff(1:N, i); k = nb(end); nb = nb(1:end-1); v = (Xc(:, nb) - Xc(:, k)) \ (Xc(:, i) - Xc(:, k)); Wf(i, nb) = v; Wf(i, k) = 1 - sum(v); end
R0 = X - X*Wf'; mres = mean(R0(iS, :)); sres = std(R0(iS, :)); mraw = mean(X(iS, :)); sraw = std(X(iS, :)); dstd = std(diff(X(iS, :)));
nE = numel(iE); days = nE/per; H = per; warm = 100; n = warm + H + 1; s0s = round(linspace(warm + 50, nE - H - 5, 20));
fprintf('Real data: %d complete healthy test samples (%.1f days); residual std %.2f degC, raw std %.2f degC (means over motes)\n', nE, days, mean(sres), mean(sraw));
% threshold: the smallest grid level above which the false-alarm rate stays at or below the target
pickfrom = @(lv, fv, tgt) lv(min(numel(lv), max([0, find(fv > tgt, 1, 'last')]) + 1));
% windows: rows (g0 - warm):(g0 + H) of X, fault from position warm + 2 on
mk = @(j, s0) X(iE(1) - 1 + s0 + (-warm:H), :);
nm = {'raw CUSUM', 'residual CUSUM', 'residual Shewhart (5)', 'residual EWMA (0.1)', 'residual GLR (w = 100)'}; nq = numel(nm);
dr = 2./sraw; dz = 2./sres; lam = 0.1; wg = 100;
% ===== (a) single-sensor detectors and the size estimate; bias delta on one mote =====
% false alarms per day on the healthy test days, restart after every alarm, for a grid of thresholds at once (one row per threshold)
nh = 80; Ze = ((X(iE, :) - X(iE, :)*Wf') - mres)./sres; Zre = (X(iE, :) - mraw)./sraw; Ce = cumsum([zeros(1, N); Ze]);
grid = {logspace(0, 5, nh)', logspace(0, 5, nh)', linspace(0.2, 60, nh)', linspace(0.02, 15, nh)', logspace(-1, 5, nh)'};
NA = zeros(nh, nq); W1 = zeros(nh, N); W2 = W1; g = W1; bs = W1; cnt = zeros(nh, 1); r0 = zeros(nh, 1);
for t = 1:nE
    W1 = max(0, W1 + dr.*Zre(t, :) - dr.^2/2); W2 = max(0, W2 + dz.*Ze(t, :) - dz.^2/2); g = (1 - lam)*g + lam*Ze(t, :);
    bs = bs + Ze(t, :); cnt = cnt + 1; be = cnt == 5; sh = -inf(nh, 1); sh(be) = max(bs(be, :), [], 2)/sqrt(5);
    ks = max(0, t - wg):(t - 1); Bk = max(max(Ce(t+1, :) - Ce(ks+1, :), 0).^2./(2*(t - ks')), [], 2);
    Bm = repmat(Bk, 1, nh); Bm(ks' < r0') = -inf; glr = max(Bm, [], 1)';                 % GLR: only change points after the last restart
    al = [max(W1, [], 2), max(W2, [], 2), sh, max(g, [], 2), glr] >= [grid{:}]; NA = NA + al;
    W1(al(:, 1), :) = 0; W2(al(:, 2), :) = 0; g(al(:, 4), :) = 0; r0(al(:, 5)) = t; bs(be, :) = 0; cnt(be) = 0;
end
hstar = arrayfun(@(q) pickfrom(grid{q}', NA(:, q)'/days, 1), 1:nq);
edge = arrayfun(@(q) hstar(q) == grid{q}(1) || hstar(q) == grid{q}(end), 1:nq); if any(edge), warning('threshold at the edge of its grid: %s', strjoin(nm(edge), ', ')); end
for stage = 2
    if stage == 1, jobs = {}; else
        dls = [1 2 3]; jobs = cell(1, 3); meta = cell(1, 3);
        for idl = 1:3
            Xw = zeros(n, N, 8*numel(s0s)); q = 0; mm = zeros(8*numel(s0s), 2);
            for j = 1:N, for s0 = s0s, q = q + 1; w = mk(j, s0); w(warm+2:end, j) = w(warm+2:end, j) + dls(idl); Xw(:, :, q) = w; mm(q, :) = [j s0]; end, end
            jobs{idl} = Xw; meta{idl} = mm;
        end
    end
    for ij = 1:numel(jobs)
        Xw = jobs{ij}; [nn, ~, K] = size(Xw); Xr = reshape(permute(Xw, [1 3 2]), nn*K, N);
        Z = reshape(((Xr - Xr*Wf') - mres)./sres, nn, K, N); Zr = reshape((Xr - mraw)./sraw, nn, K, N);
        Cz = cumsum(cat(1, zeros(1, K, N), Z), 1);
        S = zeros(nn, K, nq); W1 = zeros(K, N); W2 = W1; g = W1; bs = W1; sh = -inf(K, 1); lz = zeros(K, N, 2); TA = zeros(K, 2); JA = TA; NUH = TA;
        for t = 1:nn
            W1 = max(0, W1 + dr.*reshape(Zr(t, :, :), K, N) - dr.^2/2); W2 = max(0, W2 + dz.*reshape(Z(t, :, :), K, N) - dz.^2/2);
            lz(:, :, 1) = (W1 == 0)*t + (W1 > 0).*lz(:, :, 1); lz(:, :, 2) = (W2 == 0)*t + (W2 > 0).*lz(:, :, 2);
            zt = reshape(Z(t, :, :), K, N); bs = bs + zt; if mod(t, 5) == 0, sh = max(bs/sqrt(5), [], 2); bs(:) = 0; end
            g = (1 - lam)*g + lam*zt;
            ks = max(0, t - wg):(t - 1); dC = reshape(Cz(t+1, :, :), 1, K, N) - Cz(ks + 1, :, :);
            gl = reshape(max(max(dC, 0).^2./(2*(t - ks')), [], 1), K, N);
            S(t, :, :) = reshape([max(W1, [], 2), max(W2, [], 2), sh, max(g, [], 2), max(gl, [], 2)], 1, K, nq);
            if stage == 2
                for kd = 1:2
                    Wk = W1; if kd == 2, Wk = W2; end
                    [mx, jj] = max(Wk, [], 2); nw = TA(:, kd) == 0 & mx >= hstar(kd);
                    TA(nw, kd) = t; JA(nw, kd) = jj(nw); NUH(nw, kd) = lz(sub2ind([K N 2], find(nw), jj(nw), kd*ones(sum(nw), 1)));
                end
            end
        end
        res{ij} = struct('S', S, 'TA', TA, 'JA', JA, 'NUH', NUH, 'Xw', Xw); %#ok<SAGROW>
    end
end
% delays at the operating point, bias 2 degC
D = nan(nq, 3);
for q = 1:nq
    Sq = res{2}.S(:, :, q); bad = any(Sq(1:warm+1, :) >= hstar(q), 1); T = zeros(1, size(Sq, 2));
    for k = find(~bad), a = find(Sq(warm+2:end, k) >= hstar(q), 1); if isempty(a), T(k) = NaN; else, T(k) = a; end, end
    T = T(~bad); D(q, :) = [mean(min(T, H), 'omitnan')*5/60, mean(isnan(T)), mean(bad)];
end
disp('(a) Bias +2 degC on one mote, real data, <= 1 false alarm per day:');
disp(array2table(round(D, 2), 'RowNames', nm, 'VariableNames', {'ADD_hours', 'missed_in_24h', 'dropped_alarm_before_fault'}));
% size estimate: mean of the signal over (nu_hat, T + 50], for the raw and residual CUSUM, only when the right mote alarms
E = zeros(3, 7); EO = zeros(3, 5);
for idl = 1:3
    r = res{idl}; mm = meta{idl}; out = nan(size(mm, 1), 2); ok2 = false(size(mm, 1), 2); orc = zeros(size(mm, 1), 2);
    for k = 1:size(mm, 1)
        j = mm(k, 1); w = r.Xw(:, :, k); sigs = [w(:, j) - mraw(j), (w(:, j) - w*Wf(j, :)') - mres(j)];
        orc(k, :) = mean(sigs(warm + 2:warm + 51, :), 1);                       % true start known: mean of the first 50 faulty samples
        for kd = 1:2
            Ta = r.TA(k, kd); if Ta <= warm + 1 || r.JA(k, kd) ~= j || Ta + 50 > n, continue; end
            ok2(k, kd) = true; out(k, kd) = mean(sigs(r.NUH(k, kd) + 1:Ta + 50, kd));
        end
    end
    E(idl, :) = [dls(idl), mean(out(ok2(:, 1), 1)), sqrt(mean((out(ok2(:, 1), 1) - dls(idl)).^2)), mean(ok2(:, 1)), ...
                 mean(out(ok2(:, 2), 2)), sqrt(mean((out(ok2(:, 2), 2) - dls(idl)).^2)), mean(ok2(:, 2))];
    EO(idl, :) = [dls(idl), mean(orc(:, 1)), sqrt(mean((orc(:, 1) - dls(idl)).^2)), mean(orc(:, 2)), sqrt(mean((orc(:, 2) - dls(idl)).^2))];
end
disp('(b) Size estimate on real data (degC), runs where the right mote alarms:');
disp(array2table(round(E, 2), 'VariableNames', {'true_bias', 'raw_mean', 'raw_RMSE', 'raw_used', 'residual_mean', 'residual_RMSE', 'residual_used'}));
disp('    Same with the true start known (mean of the first 50 faulty samples, all runs):');
disp(array2table(round(EO, 2), 'VariableNames', {'true_bias', 'raw_mean', 'raw_RMSE', 'residual_mean', 'residual_RMSE'}));
% ===== (c) diagnosis: three CUSUMs per mote, BIC choice on the 50 samples after the alarm =====
rho = 1.8; rdn = 0.3; d1 = 2./sres;
llrUp = @(z) -log(rho) + (1 - 1/rho^2)*z.^2/2; llrDn = @(z) -log(rdn) + (1 - 1/rdn^2)*z.^2/2;
ftn = {'bias', 'drift', 'noise', 'stuck'}; nwin = 50; kk = (1:nwin)'; Xd = [ones(nwin, 1) kk - mean(kk)]; pen = @(p) 0.5*p*log(nwin);
gridb = logspace(0, 5, nh)'; NB = zeros(nh, 3); Wb = zeros(nh, N, 3); De = diff(X(iE(1) - 1:iE(end), :))./dstd;   % thresholds: each detector restarted after its own alarms
for t = 1:nE
    Wb(:, :, 1) = max(0, Wb(:, :, 1) + d1.*Ze(t, :) - d1.^2/2); Wb(:, :, 2) = max(0, Wb(:, :, 2) + llrUp(Ze(t, :))); Wb(:, :, 3) = max(0, Wb(:, :, 3) + llrDn(De(t, :)));
    al = squeeze(max(Wb, [], 2)) >= gridb; NB = NB + al; for k3 = 1:3, Wb(al(:, k3), :, k3) = 0; end
end
hb = arrayfun(@(k3) pickfrom(gridb', NB(:, k3)'/days, 1/3), 1:3);
for stage = 2
    if stage == 1, jobs = {}; else
        jobs = cell(1, 4); meta = zeros(8*numel(s0s), 2); q = 0;
        for j = 1:N, for s0 = s0s, q = q + 1; meta(q, :) = [j s0]; end, end
        for f = 1:4
            Xw = zeros(n + 1, N, size(meta, 1));
            for q = 1:size(meta, 1)
                j = meta(q, 1); w = X(iE(1) - 1 + meta(q, 2) + (-warm-1:H), :); a = warm + 3;   % one extra leading row for the first difference; the fault starts after row warm + 2
                switch f
                    case 1, w(a:end, j) = w(a:end, j) + 2;
                    case 2, w(a:end, j) = w(a:end, j) + (1:size(w, 1) - a + 1)'*2/per;      % +2 degC per day
                    case 3, w(a:end, j) = w(a:end, j) + sqrt(3)*sres(j)*randn(size(w, 1) - a + 1, 1);
                    case 4, w(a:end, j) = w(a - 1, j);
                end
                Xw(:, :, q) = w;
            end
            jobs{f} = Xw;
        end
    end
    for ij = 1:numel(jobs)
        Xw = jobs{ij}; [nn, ~, K] = size(Xw); Xr = reshape(permute(Xw, [1 3 2]), nn*K, N);
        Z = reshape(((Xr - Xr*Wf') - mres)./sres, nn, K, N); DD = permute(cat(1, zeros(1, N, K), diff(Xw, 1, 1)./dstd), [1 3 2]);   % first difference, nn x K x N
        Wb = zeros(K, N, 3); M3 = -inf(nn, 3); TA = zeros(K, 1); JA = TA; G = zeros(nn, K);
        for t = 2:nn
            zt = reshape(Z(t, :, :), K, N); dt = reshape(DD(t, :, :), K, N);
            Wb(:, :, 1) = max(0, Wb(:, :, 1) + d1.*zt - d1.^2/2); Wb(:, :, 2) = max(0, Wb(:, :, 2) + llrUp(zt)); Wb(:, :, 3) = max(0, Wb(:, :, 3) + llrDn(dt));
            if stage == 1, M3(t, :) = squeeze(max(Wb, [], 2))'; else
                [Gm, jj] = max(max(Wb./reshape(hb, 1, 1, 3), [], 3), [], 2); G(t, :) = Gm';
                nw = TA == 0 & Gm >= 1; TA(nw) = t; JA(nw) = jj(nw);
            end
        end
        if stage == 2
            conf = zeros(1, 6); dl = [];
            for k = 1:K
                if any(G(2:warm+2, k) >= 1), continue; end
                if TA(k) == 0 || TA(k) + nwin > nn, conf(6) = conf(6) + 1; continue; end
                j = meta(k, 1); if JA(k) ~= j, conf(5) = conf(5) + 1; continue; end
                zw = squeeze(Z(TA(k) + (1:nwin), k, j)); dw = squeeze(DD(TA(k) + (1:nwin), k, j)); gg = -inf(1, 4);
                gg(1) = nwin*mean(zw)^2/2 - pen(1); b = Xd\zw; gg(2) = sum((Xd*b).^2)/2 - pen(2);
                vv = mean(zw.^2); gg(3) = nwin/2*(vv - 1 - log(vv)) - pen(1);
                vv = max(mean(dw.^2), 1e-3); if vv < 1, gg(4) = nwin/2*(vv - 1 - log(vv)) - pen(1); end
                [~, c] = max(gg); conf(c) = conf(c) + 1; dl(end+1) = TA(k) - warm - 2; %#ok<SAGROW>
            end
            CONF(ij, :) = conf/sum(conf); DLY(ij) = mean(dl)*5/60; %#ok<SAGROW>
        end
    end
end
fprintf('(c) Diagnosis on real data: thresholds (mean, variance-up, variance-down) = %.1f %.1f %.1f, each <= 1/3 false alarm per day\n', hb);
disp(array2table(round([CONF DLY'], 2), 'RowNames', ftn, 'VariableNames', {'bias', 'drift', 'noise', 'stuck', 'wrong_mote', 'missed', 'ADD_hours'}));
% ===== (d) no noise model: Gaussian CUSUM promise vs conformal e-detector on the real residuals =====
gam = 8*per;                                                                % per-mote ARL0 target; 8 motes -> at most 1 false alarm per day promised
sieg = @(Dl, b) (exp(-2*Dl.*b) + 2*Dl.*b - 1)./(2*Dl.^2); hC = fzero(@(h) sieg(-1/2, h + 1.166) - gam, [0.5 40]);
epsg = 0.1:0.2:0.9; ZS = (R0(iS, :) - mres)./sres; ZE = (R0(iE, :) - mres)./sres; ncal = numel(iS);
med = median(ZS); SA = sort(abs(ZS - med));
Wc = zeros(1, N); Rn = zeros(1, N); fa = [0 0];
for t = 1:nE
    z = ZE(t, :); Wc = max(0, Wc + z - 0.5);
    p = zeros(1, N); for i = 1:N, p(i) = (sum(SA(:, i) >= abs(z(i) - med(i))) + rand)/(ncal + 1); end   % smoothed conformal p-value (as 10.3)
    p = min(p, 1); e = mean(epsg'.*p.^(epsg' - 1), 1); Rn = (1 + Rn).*e;
    if max(Wc) >= hC, fa(1) = fa(1) + 1; Wc(:) = 0; end
    if max(Rn) >= gam, fa(2) = fa(2) + 1; Rn(:) = 0; end
end
fprintf('(d) Promised: at most 1 false alarm per day (per-mote ARL0 = %d). Realised on the healthy test days: Gaussian CUSUM %.2f, conformal e-detector %.2f per day\n', gam, fa/days);
lag1 = mean(arrayfun(@(i) subsref(corrcoef(ZE(1:end-1, i), ZE(2:end, i)), struct('type', '()', 'subs', {{1, 2}})), 1:N));
fprintf('    Mean lag-1 autocorrelation of the real residuals: %.2f (the conformal guarantee assumes independent, exchangeable samples)\n', lag1);
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; bar(categorical(nm), D(:, 1)); ylabel('ADD (hours)'); title('Bias +2 degC, real data, <= 1 false alarm/day'); grid on;
nexttile; bar(categorical(ftn), CONF(:, 1:4), 'stacked'); legend(ftn, 'Location', 'eastoutside'); ylabel('fraction of runs'); title('Diagnosis on real data: chosen type'); grid on; drawnow;

%% Section 13.7: multi-sensor and multidimensional detectors on real data, with injected faults ----
% ---- Section 13.7: multi-sensor and multidimensional detectors on real data, with injected faults ----
% The 8 motes as one vector (complete rows of the healthy part, as 13.6). Three injected faults:
%   correlation break : from the fault on, every mote replays its OWN readings from 1-2 days earlier, so each mote alone
%                       still looks like a normal temperature record, but the motes no longer move together
%   one mote +2 degC, three motes +2 degC.
% Thresholds: at most 1 false alarm per day on the healthy test days, restart after every alarm (block statistics keep
% their block grid and only reset the CUSUM). 20 start times x 8 cases per fault; delay in hours, no alarm in 24 h = miss.
clearvars -except figopts;
rng(137);
T0 = readtable('../data/intel_temp_volt_5min_full.csv'); tm = T0.time; if ~isdatetime(tm), tm = datetime(tm); end
Tm = table2array(T0(:, 2:9)); N = 8; per = 288;
dtm = @(s) datetime(s, 'InputFormat', 'yyyy-MM-dd HH:mm');
keep = all(~isnan(Tm), 2) & tm < dtm('2004-03-16 00:00'); X = Tm(keep, :); tt = tm(keep);
iF = find(tt < dtm('2004-03-03 00:00')); iS = find(tt >= dtm('2004-03-03 00:00') & tt < dtm('2004-03-06 00:00')); iE = find(tt >= dtm('2004-03-06 00:00'));
Xc = X(iF, :) - mean(X(iF, :)); Wf = zeros(N);
for i = 1:N, nb = setdiff(1:N, i); k = nb(end); nb = nb(1:end-1); v = (Xc(:, nb) - Xc(:, k)) \ (Xc(:, i) - Xc(:, k)); Wf(i, nb) = v; Wf(i, k) = 1 - sum(v); end
R0 = X - X*Wf'; mres = mean(R0(iS, :)); sres = std(R0(iS, :)); mraw = mean(X(iS, :)); sraw = std(X(iS, :));
Rc = chol(cov((X(iS, :) - mraw)./sraw));                                    % healthy covariance of the standardised vector (3-5 Mar)
nE = numel(iE); days = nE/per; H = per; warm = 100; n = warm + H + 1; s0s = round(linspace(warm + 50, nE - H - 5, 20));
m = 10; Mp = 300; VS = (X(iS, :) - mraw)./sraw; Y = VS(randperm(numel(iS), Mp), :);   % kernel: pool of healthy vectors, median bandwidth
sqd = @(A, B) max(sum(A.^2, 2) + sum(B.^2, 2)' - 2*(A*B'), 0); D2 = sqd(Y, Y); bw2 = median(D2(triu(true(Mp), 1)));
cyy = (sum(exp(-D2/(2*bw2)), 'all') - Mp)/(Mp*(Mp - 1));
dr = 2./sraw; p0 = 0.1; rv = 1.8; nh = 80; gridv = logspace(-1, 5, nh)';
mixs = @(W) sum(W + log(p0 + (1 - p0)*exp(-W)), 2);                           % mixture statistic, written stably
nm = {'per-mote CUSUM, max', 'per-mote CUSUM, sum', 'per-mote CUSUM, mixture', 'residual variance CUSUM, max', ...
      'multidimensional kernel CUSUM (MMD)', 'multivariate variance CUSUM (whitened)', 'Hotelling block-mean CUSUM (whitened)'}; nq = numel(nm);
fn = {'correlation break', 'one mote +2 degC', 'three motes +2 degC'};
% ---------- the injected-fault windows ----------
K = N*numel(s0s); FW = repmat({zeros(n, N, K)}, 1, 3); q = 0; a = warm + 2;
for j = 1:N
    for s0 = s0s
        q = q + 1; rows = iE(1) - 1 + s0 + (-warm:H);
        w = X(rows, :); lagr = randi([per, 2*per], 1, N);
        for i = 1:N, w(a:end, i) = X(rows(a:end) - lagr(i), i); end
        FW{1}(:, :, q) = w;
        w = X(rows, :); w(a:end, j) = w(a:end, j) + 2; FW{2}(:, :, q) = w;
        oth = setdiff(1:N, j); tr = [j, oth(randperm(N - 1, 2))]; w = X(rows, :); w(a:end, tr) = w(a:end, tr) + 2; FW{3}(:, :, q) = w;
    end
end
% ---------- job 0: healthy 3-5 Mar (kernel drift); job 1: healthy test days (thresholds); jobs 2-4: the three faults ----------
for job = 0:4
    if job == 0, Xw = X(iS, :); elseif job == 1, Xw = X(iE, :); else, Xw = FW{job - 1}; end
    [nn, ~, KK] = size(Xw); Xr = reshape(permute(Xw, [1 3 2]), nn*KK, N);
    Vr = (Xr - mraw)./sraw; Zr = ((Xr - Xr*Wf') - mres)./sres; Zwr = Vr/Rc;
    V3 = permute(reshape(Vr, nn, KK, N), [1 3 2]); Z3 = permute(reshape(Zr, nn, KK, N), [1 3 2]); W3 = permute(reshape(Zwr, nn, KK, N), [1 3 2]);
    incV = reshape(-N/2*log(rv) + (1 - 1/rv)*sum(Zwr.^2, 2)/2, nn, KK);
    nbw = floor(nn/m); nbK = nbw*KK;
    Vb = reshape(permute(reshape(V3(1:nbw*m, :, :), m, nbw, N, KK), [1 3 2 4]), m, N, nbK);   % blocks: m x N x (block, window)
    Wb = reshape(permute(reshape(W3(1:nbw*m, :, :), m, nbw, N, KK), [1 3 2 4]), m, N, nbK);
    win = zeros(nbK, 1);
    for aa = 1:m-1, for bb = aa+1:m, win = win + exp(-squeeze(sum((Vb(aa, :, :) - Vb(bb, :, :)).^2, 2))/(2*bw2)); end, end
    win = 2*win/(m*(m - 1));
    crs = mean(reshape(mean(exp(-sqd(reshape(permute(Vb, [1 3 2]), m*nbK, N), Y)/(2*bw2)), 2), m, nbK), 1)';
    MMD = reshape(win - 2*crs + cyy, nbw, KK);
    T2 = reshape(m*sum(squeeze(mean(Wb, 1)).^2, 1), nbw, KK);
    if job == 0, srt = sort(MMD(:)); kd = srt(ceil(0.9*numel(srt))); continue; end   % kernel drift: 90th percentile of healthy block MMD^2
    bm = MMD - kd; incH = (T2 - N)/sqrt(2*N) - 0.5;
    if job == 1                                                                % one row per threshold, restart after every alarm
        NA = zeros(nh, nq); Wp = zeros(nh, N); Wm = Wp; Ws = Wp; Wx = Wp; Wv = Wp; Wk = zeros(nh, 1); Ww = Wk; Wh = Wk;
        for t = 1:nn
            v = V3(t, :, 1); z = Z3(t, :, 1);
            Wp = max(0, Wp + dr.*v - dr.^2/2); Wm = max(0, Wm - dr.*v - dr.^2/2);
            Ws = max(0, Ws + dr.*v - dr.^2/2); Wx = max(0, Wx + dr.*v - dr.^2/2);
            Wv = max(0, Wv - log(rv) + (1 - 1/rv^2)*z.^2/2); Ww = max(0, Ww + incV(t));
            if mod(t, m) == 0 && t/m <= nbw, Wk = max(0, Wk + bm(t/m)); Wh = max(0, Wh + incH(t/m)); end
            al = [max(max(Wp, Wm), [], 2), sum(Ws, 2), mixs(Wx), max(Wv, [], 2), Wk, Ww, Wh] >= gridv; NA = NA + al;
            Wp(al(:, 1), :) = 0; Wm(al(:, 1), :) = 0; Ws(al(:, 2), :) = 0; Wx(al(:, 3), :) = 0; Wv(al(:, 4), :) = 0;
            Wk(al(:, 5)) = 0; Ww(al(:, 6)) = 0; Wh(al(:, 7)) = 0;
        end
        pickfrom = @(lv, fv, tgt) lv(min(numel(lv), max([0, find(fv > tgt, 1, 'last')]) + 1));
        hstar = arrayfun(@(qq) pickfrom(gridv', NA(:, qq)'/days, 1), 1:nq);
        if any(hstar == gridv(1) | hstar == gridv(end)), warning('a threshold is at the edge of its grid'); end
    else                                                                       % fault windows: first alarm after the warm-up
        S = zeros(nn, KK, nq); Wp = zeros(KK, N); Wm = Wp; Wv = Wp; Wk = zeros(KK, 1); Ww = Wk; Wh = Wk;
        for t = 1:nn
            v = reshape(V3(t, :, :), N, KK)'; z = reshape(Z3(t, :, :), N, KK)';
            Wp = max(0, Wp + dr.*v - dr.^2/2); Wm = max(0, Wm - dr.*v - dr.^2/2);
            Wv = max(0, Wv - log(rv) + (1 - 1/rv^2)*z.^2/2); Ww = max(0, Ww + incV(t, :)');
            if mod(t, m) == 0, Wk = max(0, Wk + bm(t/m, :)'); Wh = max(0, Wh + incH(t/m, :)'); end
            S(t, :, :) = reshape([max(max(Wp, Wm), [], 2), sum(Wp, 2), mixs(Wp), max(Wv, [], 2), Wk, Ww, Wh], 1, KK, nq);
        end
        for qq = 1:nq
            Sq = S(:, :, qq); bad = any(Sq(1:warm + 1, :) >= hstar(qq), 1); T = nan(1, KK);
            for k = find(~bad), aT = find(Sq(warm + 2:end, k) >= hstar(qq), 1); if ~isempty(aT), T(k) = aT; end, end
            T = T(~bad); ADD(qq, job - 1) = mean(min(T, H))*5/60; MISS(qq, job - 1) = mean(isnan(T)); DROP(qq, job - 1) = mean(bad); %#ok<SAGROW>
        end
    end
end
vn = matlab.lang.makeValidName(fn);
disp('Real data, 8 motes as one vector, <= 1 false alarm per day: ADD in hours (no alarm in 24 h counted as 24 h)');
disp(array2table(round(ADD, 1), 'RowNames', nm, 'VariableNames', vn));
disp('fraction of runs with no alarm within 24 h:'); disp(array2table(round(MISS, 2), 'RowNames', nm, 'VariableNames', vn));
disp('fraction of runs dropped (alarm before the fault):'); disp(array2table(round(DROP, 2), 'RowNames', nm, 'VariableNames', vn));
figure(figopts{:}, 'Position', [100 100 1000 400]);
bar(categorical(nm), ADD); ylabel('ADD (hours, 24 = no alarm)'); legend(fn, 'Location', 'northwest'); grid on;
title('Real data, injected faults: multi-sensor and multidimensional detectors at <= 1 false alarm/day'); drawnow;
