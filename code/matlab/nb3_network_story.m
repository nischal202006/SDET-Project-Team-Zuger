%% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
% Figure style: force a light theme (R2025a+ otherwise follows the OS dark mode)
clear; close all;
figopts = {'Color','w'};
if ~isMATLABReleaseOlderThan('R2025a'), figopts = [figopts, {'Theme','light'}]; end

%% Section 8.2: network model, neighbour prediction, and checks ----
% ---- Section 8.2: network model, neighbour prediction, and checks ----
rng(70);
gx = 4; N = gx^2; [ix, iy] = meshgrid(1:gx, 1:gx); P = [ix(:) iy(:)];       % sensor i sits at grid point P(i,:)
Dm = sqrt((P(:,1) - P(:,1)').^2 + (P(:,2) - P(:,2)').^2);
nbm = (Dm == 1);                                                            % 4-neighbour graph
Lc = chol(exp(-Dm/2), 'lower');                                             % spatially smooth field: corr = exp(-distance/2)
sc = 1.0; rc = 0.95; rs = 0.9; sn = 1;                                      % common-field std and AR(1) coefficient, smooth-field AR(1), noise std
mu = 20 + 0.5*randn(1, N);                                                  % sensor offsets

Ttr = 8000; c = sc*randn; s = randn(1, N)*Lc'; Xtr = zeros(Ttr, N);          % one long healthy record: fit on the first half, validate on the second
for t = 1:Ttr
    c = rc*c + sqrt(1 - rc^2)*sc*randn;  s = rs*s + sqrt(1 - rs^2)*randn(1, N)*Lc';
    Xtr(t, :) = mu + c + s + sn*randn(1, N);
end
fit = 1:Ttr/2; val = Ttr/2+1:Ttr;
Xc = Xtr - mean(Xtr(fit, :));
Wfit = zeros(N);                                                            % row i: weights of the neighbours of sensor i (sum = 1)
for i = 1:N
    nb = find(nbm(i, :)); k = nb(end); nb = nb(1:end-1);
    v = (Xc(fit, nb) - Xc(fit, k)) \ (Xc(fit, i) - Xc(fit, k));              % constrained least squares: substitute w_k = 1 - sum(v)
    Wfit(i, nb) = v;  Wfit(i, k) = 1 - sum(v);
end
res = Xtr - Xtr*Wfit';  mres = mean(res(fit, :));  sigr = std(res(val, :));  % residual offset and std (validation half)
mraw = mean(Xtr(fit, :));  sigraw = std(Xtr(val, :));

Cr = corrcoef(res(val, :));  off = ~eye(N);
fprintf('Raw std per sensor: mean %.2f | residual std: mean %.2f (noise std alone: %.2f)\n', mean(sigraw), mean(sigr), sn);
fprintf('Sensors whose residual std is below the raw std: %d of %d\n', sum(sigr < sigraw), N);
fprintf('Weight sums: min %.3f, max %.3f (constrained to 1)\n', min(sum(Wfit, 2)), max(sum(Wfit, 2)));
fprintf('Mean |corr| of residuals: neighbours %.3f, non-neighbours %.3f; raw readings: %.3f\n', ...
        mean(abs(Cr(nbm))), mean(abs(Cr(off & ~nbm))), mean(abs(corrcoef(Xtr(val, :))), 'all'));

figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; bar([sigraw' sigr']); yline(sn, 'k--', 'noise std'); grid on; xlabel('sensor'); ylabel('std');
legend('raw reading', 'neighbour residual', 'Location', 'northeast'); title('The residual removes the common and smooth fields');
nexttile; tt = val(1:1500); plot(tt, Xtr(tt, 6) - mraw(6), 'Color', [.6 .6 .6]); hold on; plot(tt, res(tt, 6) - mres(6), 'LineWidth', 1.1);
grid on; xlabel('t'); ylabel('deviation'); legend('raw, sensor 6', 'residual, sensor 6'); title('One sensor: raw reading vs. residual');
drawnow;

%% Section 8.3: global event, local event and single-sensor fault, same shift for all three ----
% ---- Section 8.3: global event, local event and single-sensor fault, same shift for all three ----
rng(71);
R = 1000; nu = 1000; Tpost = 300; Tt = nu + Tpost; delta = 2;               % delta = 2 = 6 dB in units of the noise std
Sh = zeros(3, N); Sh(1, 6) = delta; Sh(2, :) = delta; Sh(3, [6 7 10 11]) = delta;   % 1: fault on sensor 6, 2: global event, 3: 2x2 block event
snames = {'single-sensor fault', 'global event', '2x2 local event'};
dr = delta./sigraw;  dz = delta./sigr;                                      % each detector tuned to a shift of delta on sensor i
pfa0 = 0.05; Mx = zeros(R, Tt, 3, 2, 'single'); hs = zeros(1, 2);
Tc = nan(R, 3, 2); jm = zeros(R, 3, 2); sup = zeros(R, 3, 2);
for pass = 1:2
    rng(72);
    c = sc*randn(R, 1); s = randn(R, N)*Lc';
    Wd = zeros(R, N, 3, 2); Mrun = -inf(R, 3, 2);
    for t = 1:Tt
        c = rc*c + sqrt(1 - rc^2)*sc*randn(R, 1);  s = rs*s + sqrt(1 - rs^2)*randn(R, N)*Lc';
        X0 = mu + c + s + sn*randn(R, N);
        for q = 1:3
            X = X0; if t > nu, X = X + Sh(q, :); end
            zr = (X - mraw)./sigraw;  zz = ((X - X*Wfit') - mres)./sigr;
            Wd(:, :, q, 1) = max(0, Wd(:, :, q, 1) + dr.*zr - dr.^2/2);
            Wd(:, :, q, 2) = max(0, Wd(:, :, q, 2) + dz.*zz - dz.^2/2);
            for dd = 1:2
                [G, jj] = max(Wd(:, :, q, dd), [], 2);
                if pass == 1
                    Mrun(:, q, dd) = max(Mrun(:, q, dd), G);  Mx(:, t, q, dd) = Mrun(:, q, dd);
                else
                    nw = isnan(Tc(:, q, dd)) & G >= hs(dd);
                    Tc(nw, q, dd) = t;  jm(nw, q, dd) = jj(nw);
                    sp = sum(Wd(:, :, q, dd) >= 0.5*G, 2);  sup(nw, q, dd) = sp(nw);
                end
            end
        end
    end
    if pass == 1
        for dd = 1:2, sorted = sort(Mx(:, nu, 1, dd)); hs(dd) = sorted(ceil((1 - pfa0)*R)); end
    end
end
dn = {'raw CUSUM', 'residual CUSUM'};
for dd = 1:2
    fprintf('\n%s (threshold %.2f, PFA = %.3f):\n', dn{dd}, hs(dd), mean(Tc(:, 1, dd) <= nu));
    rows = zeros(3, 4);
    for q = 1:3
        ok = ~(Tc(:, q, dd) <= nu);  det = ok & ~isnan(Tc(:, q, dd));
        rows(q, 1) = sum(det)/sum(ok);                                      % alarm rate after the shift
        rows(q, 2) = mean(Tc(det, q, dd) - nu);                             % delay of the detected runs
        rows(q, 3) = mean(sup(det, q, dd) == 1);                            % alarm shows ONE dominant sensor
        rows(q, 4) = mean(jm(det, q, dd) == 6);                             % the argmax sensor is sensor 6
    end
    disp(array2table(rows, 'RowNames', snames, 'VariableNames', {'alarm_rate', 'delay', 'one_dominant_sensor', 'argmax_is_6'}));
end

%% Section 8.4: ROC curves (ADD vs. PFA) and ADD vs. SNR for a single-sensor fault, raw vs. residual CUSUM ----
% ---- Section 8.4: ROC curves (ADD vs. PFA) and ADD vs. SNR for a single-sensor fault, raw vs. residual CUSUM ----
rng(73);
R = 1000; nu = 1000; Tpost = 300; Tt = nu + Tpost;
snrdB = -6:2:6;  i6 = find(snrdB == 6);                                     % SNR = 10 log10(delta^2/sigma_noise^2); left panel at 6 dB (delta = 2)
pfaT = [0.01 0.02 0.05 0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9 0.95];  k0 = find(pfaT == 0.05);
PFA = zeros(numel(pfaT), 2, numel(snrdB)); ADD = PFA; CENS = PFA;
for q = 1:numel(snrdB)
    dl = sn*10^(snrdB(q)/20);  dr = dl./sigraw;  dz = dl./sigr;             % fault size and the matching detector tuning
    c = sc*randn(R, 1); s = randn(R, N)*Lc';
    Wd = zeros(R, N, 2); Mrun = -inf(R, 2); Mx = zeros(R, Tt, 2, 'single');
    for t = 1:Tt
        c = rc*c + sqrt(1 - rc^2)*sc*randn(R, 1);  s = rs*s + sqrt(1 - rs^2)*randn(R, N)*Lc';
        X = mu + c + s + sn*randn(R, N);
        if t > nu, X(:, 6) = X(:, 6) + dl; end
        zr = (X - mraw)./sigraw;  zz = ((X - X*Wfit') - mres)./sigr;
        Wd(:, :, 1) = max(0, Wd(:, :, 1) + dr.*zr - dr.^2/2);
        Wd(:, :, 2) = max(0, Wd(:, :, 2) + dz.*zz - dz.^2/2);
        Mrun = max(Mrun, squeeze(max(Wd, [], 2)));  Mx(:, t, :) = Mrun;
    end
    for dd = 1:2
        Mr = Mx(:, :, dd);  sorted = sort(Mr(:, nu));
        for k = 1:numel(pfaT)
            h = sorted(max(1, ceil((1 - pfaT(k))*R)));
            T = sum(Mr < h, 2) + 1;  ok = T > nu;
            PFA(k, dd, q) = mean(~ok);  ADD(k, dd, q) = mean(min(T(ok), Tt) - nu);  CENS(k, dd, q) = mean(T(ok) > Tt);
        end
    end
end
figure(figopts{:}, 'Position', [100 100 1100 430]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
mk = {'o', 's'}; cols = lines(2); dn = {'raw CUSUM', 'neighbour-residual CUSUM'};
nexttile; hold on;
for dd = 1:2, plot(PFA(:, dd, i6), ADD(:, dd, i6), ['-' mk{dd}], 'Color', cols(dd, :), 'MarkerFaceColor', cols(dd, :), 'LineWidth', 1.2); end
xlim([0 1]); ylim([0 1.1*max(max(ADD(:, :, i6)))]); grid on; box on; xlabel('PFA'); ylabel('ADD (samples)');
legend(dn, 'Location', 'northeast'); title(sprintf('ADD vs. PFA, SNR = 6 dB, change after \\nu = %d', nu));
nexttile; hold on;
for dd = 1:2, plot(snrdB, squeeze(ADD(k0, dd, :)), ['-' mk{dd}], 'Color', cols(dd, :), 'MarkerFaceColor', cols(dd, :), 'LineWidth', 1.2); end
grid on; box on; xlabel('SNR = 10 log_{10}(\delta^2/\sigma^2) (dB)'); ylabel('ADD (samples)'); legend(dn, 'Location', 'northeast');
title('ADD vs. SNR at PFA = 0.05'); drawnow;
disp('ADD vs. PFA at SNR = 6 dB:'); disp(array2table([pfaT' squeeze(ADD(:, :, i6))], 'VariableNames', {'PFA', 'raw', 'residual'}));
disp('ADD vs. SNR at PFA = 0.05:'); disp(array2table([snrdB' squeeze(ADD(k0, :, :))'], 'VariableNames', {'SNR_dB', 'raw', 'residual'}));
if any(CENS(:)), fprintf('Some runs had no alarm within %d post-change samples (max fraction %.3f); their delay is counted as %d.\n', Tpost, max(CENS(:)), Tpost); end

%% Section 9.2: three detectors per sensor, and the classifier on the 50 samples after the alarm ----
% ---- Section 9.2: three detectors per sensor, and the classifier on the 50 samples after the alarm ----
rng(81);
R = 400; nu = 1000; Tpost = 400; Tt = nu + Tpost; jf = 6; pfa0 = 0.05; nwin = 50;
delta = 2; ramp = 0.05; sdn = 1;                                            % bias size, drift per sample, extra noise std = sqrt(3)*sdn
ftn = {'bias', 'drift', 'noise increase', 'stuck-at', 'healthy'};
dstd = std(diff(Xtr(val, :)));                                              % std of the raw first difference
d1 = delta./sigr;  rho = 1.8;  rdn = 0.3;                                   % mean CUSUM tuning, std ratio of the noise detector, std ratio of the stuck detector
llrUp = @(z) -log(rho) + (1 - 1/rho^2)*z.^2/2;                              % variance-increase LLR (standardised residual)
llrDn = @(z) -log(rdn) + (1 - 1/rdn^2)*z.^2/2;                              % variance-decrease LLR (standardised first difference)
% --- pass 1: thresholds from healthy data only, each detector at PFA = pfa0/3 (union bound)
c = sc*randn(R, 1); s = randn(R, N)*Lc'; W = zeros(R, N, 3); Mrun = -inf(R, 3); Xp = mu + c + s + sn*randn(R, N);
for t = 1:nu
    c = rc*c + sqrt(1 - rc^2)*sc*randn(R, 1);  s = rs*s + sqrt(1 - rs^2)*randn(R, N)*Lc';
    X = mu + c + s + sn*randn(R, N);  zz = ((X - X*Wfit') - mres)./sigr;  dd = (X - Xp)./dstd;  Xp = X;
    W(:, :, 1) = max(0, W(:, :, 1) + d1.*zz - d1.^2/2);
    W(:, :, 2) = max(0, W(:, :, 2) + llrUp(zz));
    W(:, :, 3) = max(0, W(:, :, 3) + llrDn(dd));
    Mrun = max(Mrun, squeeze(max(W, [], 2)));
end
hk = zeros(1, 3); for k = 1:3, sorted = sort(Mrun(:, k)); hk(k) = sorted(ceil((1 - pfa0/3)*R)); end
fprintf('Thresholds (mean, variance-up, variance-down): %.2f  %.2f  %.2f\n', hk);
% --- pass 2: five scenarios on the same noise; sensor 6 carries the fault
c = sc*randn(R, 1); s = randn(R, N)*Lc'; W = zeros(R, N, 3, 5); Xp = repmat(mu + c + s + sn*randn(R, N), 1, 1, 5);
Tc = nan(R, 5); jh = zeros(R, 5);
X6f = zeros(R, Tt, 5, 'single'); Z6 = X6f; D6 = X6f; X6t = zeros(R, Tt, 'single'); XP6 = X6t; x6hold = zeros(R, 1);
for t = 1:Tt
    c = rc*c + sqrt(1 - rc^2)*sc*randn(R, 1);  s = rs*s + sqrt(1 - rs^2)*randn(R, N)*Lc'; ex = sqrt(3)*sdn*randn(R, 1);
    X0 = mu + c + s + sn*randn(R, N);  X6t(:, t) = X0(:, jf);  XP6(:, t) = X0*Wfit(jf, :)' + mres(jf);
    if t == nu, x6hold = X0(:, jf); end
    for q = 1:5
        X = X0;
        if t > nu
            switch q
                case 1, X(:, jf) = X(:, jf) + delta;
                case 2, X(:, jf) = X(:, jf) + ramp*(t - nu);
                case 3, X(:, jf) = X(:, jf) + ex;
                case 4, X(:, jf) = x6hold;
            end
        end
        zz = ((X - X*Wfit') - mres)./sigr;  dd = (X - Xp(:, :, q))./dstd;  Xp(:, :, q) = X;
        W(:, :, 1, q) = max(0, W(:, :, 1, q) + d1.*zz - d1.^2/2);
        W(:, :, 2, q) = max(0, W(:, :, 2, q) + llrUp(zz));
        W(:, :, 3, q) = max(0, W(:, :, 3, q) + llrDn(dd));
        Rt = squeeze(max(W(:, :, :, q)./reshape(hk, 1, 1, 3), [], 3));      % R x N: normalised statistic per sensor
        [G, jj] = max(Rt, [], 2);  nw = isnan(Tc(:, q)) & G >= 1;  Tc(nw, q) = t;  jh(nw, q) = jj(nw);
        X6f(:, t, q) = X(:, jf);  Z6(:, t, q) = zz(:, jf);  D6(:, t, q) = dd(:, jf);
    end
end
% --- classifier: maximised log-likelihood gain of each fault model on the nwin samples after the alarm (BIC-style penalty)
cls = zeros(R, 5); kk = (1:nwin)'; Xd = [ones(nwin, 1) kk - mean(kk)];
pen = @(p) 0.5*p*log(nwin);
for q = 1:5
    for r = 1:R
        if isnan(Tc(r, q)) || Tc(r, q) + nwin > Tt, cls(r, q) = 0; continue; end   % no alarm (or window cut off)
        w = Tc(r, q) + (1:nwin);  zw = double(Z6(r, w, q))';  dw = double(D6(r, w, q))';
        g = -inf(1, 4);
        g(1) = nwin*mean(zw)^2/2 - pen(1);                                  % bias: free mean
        b = Xd\zw;  g(2) = sum((Xd*b).^2)/2 - pen(2);                       % drift: free intercept and slope
        v = mean(zw.^2);  g(3) = nwin/2*(v - 1 - log(v)) - pen(1);          % noise increase: free variance
        v = max(mean(dw.^2), 1e-3);  if v < 1, g(4) = nwin/2*(v - 1 - log(v)) - pen(1); end   % stuck-at: first difference collapses
        [~, cls(r, q)] = max(g);
    end
end
Conf = zeros(4, 6);                                                         % rows: true type; columns: bias, drift, noise, stuck, wrong sensor, missed
for q = 1:4
    ok = ~(Tc(:, q) <= nu);                                                 % drop runs with a false alarm before the fault
    for r = find(ok)'
        if cls(r, q) == 0, Conf(q, 6) = Conf(q, 6) + 1;
        elseif jh(r, q) ~= jf, Conf(q, 5) = Conf(q, 5) + 1;
        else, Conf(q, cls(r, q)) = Conf(q, cls(r, q)) + 1; end
    end
    Conf(q, :) = Conf(q, :)/sum(Conf(q, :));
end
fprintf('PFA of the three-detector rule: %.3f (target %.2f)\n', mean(Tc(:, 5) <= nu), pfa0);
disp(array2table(round(Conf, 3), 'RowNames', ftn(1:4), 'VariableNames', {'bias', 'drift', 'noise', 'stuck', 'wrong_sensor', 'missed'}));
ADDt = zeros(1, 4); for q = 1:4, ok = ~(Tc(:, q) <= nu) & ~isnan(Tc(:, q)); ADDt(q) = mean(Tc(ok, q) - nu); end
disp(array2table(ADDt, 'VariableNames', matlab.lang.makeValidName(ftn(1:4)), 'RowNames', {'ADD'}));
figure(figopts{:}, 'Position', [100 100 950 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; imagesc(Conf); clim([0 1]); colorbar; xticks(1:6); xticklabels({'bias', 'drift', 'noise', 'stuck', 'wrong sensor', 'missed'}); xtickangle(30);
yticks(1:4); yticklabels(ftn(1:4)); ylabel('true fault'); title('Diagnosis: fraction of runs');
for i = 1:4, for j = 1:6, text(j, i, sprintf('%.2f', Conf(i, j)), 'HorizontalAlignment', 'center', 'Color', [1 1 1]*(Conf(i, j) < 0.5)); end, end
nexttile; bar(ADDt); xticklabels(ftn(1:4)); ylabel('ADD (samples)'); grid on; title('Delay of the alarm, by fault type');
drawnow;

%% Section 10.1: self-healing -- correct the delivered reading of the diagnosed sensor ----
% ---- Section 10.1: self-healing -- correct the delivered reading of the diagnosed sensor ----
% decision at td = Tc + 50 (the classifier needs the 50 samples after the alarm); sensor 6 is the faulty one
% systems: none | self-healing (bias -> subtract the estimated bias, anything else -> neighbour prediction) | always neighbour prediction | oracle (knows type and size)
nrm = 100; sysn = {'no correction', 'self-healing', 'always neighbour prediction', 'oracle'};
RM = nan(5, 4); delivered = nan(R, Tt); hit = zeros(1, 5);                  % RM: scenario x system (RMSE over the nrm samples after the decision)
for q = 1:5
    se = zeros(R, 4); valid = false(R, 1);
    for r = 1:R
        if q == 5, td = nu + nwin; w = nu + (1:nwin);                       % healthy: force a decision at nu + 50 (as if a false alarm had occurred)
        else
            if isnan(Tc(r, q)) || Tc(r, q) <= nu || Tc(r, q) + nwin + nrm > Tt, continue; end
            td = Tc(r, q) + nwin; w = Tc(r, q) + (1:nwin);
        end
        if q == 5 && td + nrm > Tt, continue; end
        valid(r) = true;  fut = td + (1:nrm);  tr = double(X6t(r, fut));
        xf = double(X6f(r, fut, q));  xp = double(XP6(r, fut));
        % classifier on the window (same rule as in Section 9.2)
        zw = double(Z6(r, w, q))'; dw = double(D6(r, w, q))'; g = -inf(1, 4);
        g(1) = nwin*mean(zw)^2/2 - pen(1); b = Xd\zw; g(2) = sum((Xd*b).^2)/2 - pen(2);
        v = mean(zw.^2); g(3) = nwin/2*(v - 1 - log(v)) - pen(1);
        v = max(mean(dw.^2), 1e-3); if v < 1, g(4) = nwin/2*(v - 1 - log(v)) - pen(1); end
        [~, kc] = max(g);
        bhat = mean(zw)*sigr(jf);                                           % estimated bias in reading units (mean residual of the window)
        if kc == 1, ys = xf - bhat; else, ys = xp; end
        if q == 1, yo = xf - delta; elseif q == 2, yo = xf - ramp*(fut - nu); else, yo = xp; end
        if q == 5, yo = xf; end
        if r == 1 && q == 1, ex1 = [td; double(X6t(r, :))'; double(X6f(r, :, 1))'; [nan(td, 1); ys']]; end
        se(r, :) = [mean((xf - tr).^2), mean((ys - tr).^2), mean((xp - tr).^2), mean((yo - tr).^2)];
    end
    RM(q, :) = sqrt(mean(se(valid, :), 1));  hit(q) = sum(valid);
end
disp(array2table(round(RM, 3), 'RowNames', ftn, 'VariableNames', matlab.lang.makeValidName(sysn)));
fprintf('Runs used per scenario: %s\n', mat2str(hit));
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; td1 = ex1(1); tx = nu - 60:td1 + 160; Tt1 = Tt;
trueS = ex1(2:Tt1+1); fS = ex1(Tt1+2:2*Tt1+1); dS = ex1(2*Tt1+2:end);
plot(tx, trueS(tx), 'k', 'LineWidth', 1); hold on; plot(tx, fS(tx), 'Color', [0.85 0.2 0.2]); plot(td1 + (1:nrm), dS(td1 + (1:nrm)), 'Color', [0 0.5 0.2], 'LineWidth', 1.4);
xline(nu, 'r--', 'fault'); xline(td1, 'm--', 'decision'); grid on; xlabel('t'); ylabel('reading');
legend('true (fault-free)', 'faulty reading', 'delivered (self-healed)', 'Location', 'northwest'); title('One bias-fault run, sensor 6');
nexttile; bar(RM); xticklabels(ftn); xtickangle(20); ylabel('RMSE of the delivered reading'); grid on;
legend(sysn, 'Location', 'northwest'); title('Data quality after the decision'); drawnow;

%% Section 10.2: remote recalibration -- estimate the gain and offset of a drifting sensor from its neighbours and undo them ----
% ---- Section 10.2: remote recalibration -- estimate the gain and offset of a drifting sensor from its neighbours and undo them ----
% model (centred coordinates): delivered y = a*x + b, x = fault-free reading; regress y on the neighbour prediction with exponential forgetting lam
rng(92);
Rr = 20; T9 = 20000; t0 = 5000; j9 = 6; lams = [0.99 0.999 0.9999]; ev9 = 6001:T9; ramp9 = 15000;
wj = Wfit(j9, :)';                                                          % neighbour weights of the faulty sensor (sum = 1)
c = sc*randn(Rr, 1); s = randn(Rr, N)*Lc'; x6 = zeros(Rr, T9); yh = x6;     % fault-free centred reading of sensor 6, and its neighbour prediction
for t = 1:T9
    c = rc*c + sqrt(1 - rc^2)*sc*randn(Rr, 1);  s = rs*s + sqrt(1 - rs^2)*randn(Rr, N)*Lc';
    Xt = mu + c + s + sn*randn(Rr, N) - mraw;                               % centred by the healthy mean of Section 8.2
    x6(:, t) = Xt(:, j9);  yh(:, t) = Xt*wj;
end
tt9 = 1:T9; u9 = min(max((tt9 - t0)/ramp9, 0), 1);                          % 0 before the fault, then 0 -> 1 over 15000 samples
scn = {'drift (a: 1 -> 0.85, b: 0 -> 3)', 'step bias (b = 2)', 'stuck-at', 'healthy'};
sys9 = {'no correction', 'neighbour prediction', 'recalibration, lam = 0.99', 'recalibration, lam = 0.999', 'recalibration, lam = 0.9999'};
ew = @(z, lam) filter(1 - lam, [1 -lam], z, [], 2)./(1 - lam.^(1:T9));      % exponentially weighted mean with start-up correction
Zv = Xtr(val, :) - mraw;  yv = Zv*wj;  kap = sum(Zv(:, j9).*yv)/sum(yv.^2);   % healthy slope of the true reading on the prediction (kappa, from the validation half of Section 8.2)
fprintf('kappa (healthy slope of x on its neighbour prediction) = %.3f\n', kap);
rm9 = @(z) sqrt(mean((z(:, ev9) - x6(:, ev9)).^2, 'all'));                  % RMSE of a delivered reading against the fault-free reading
RMcal = zeros(4, 5);
for q = 1:4
    switch q
        case 1, y = (1 - 0.15*u9).*x6 + 3*u9;
        case 2, y = x6 + 2*(tt9 > t0);
        case 3, y = x6; y(:, tt9 > t0) = repmat(x6(:, t0), 1, T9 - t0);
        case 4, y = x6;
    end
    RMcal(q, 1:2) = [rm9(y) rm9(yh)];
    for il = 1:3
        lam = lams(il);
        my = ew(y, lam); mx = ew(yh, lam); Exy = ew(y.*yh, lam); Exx = ew(yh.^2, lam);
        sl = (Exy - mx.*my)./(Exx - mx.^2);  ah = sl/kap;  bh = my - sl.*mx; % weighted least squares of y on the neighbour prediction; slope / kappa = gain
        xh = (y - bh)./ah;  low = ~(ah >= 0.5);  xh(low) = yh(low);        % guard: a stuck sensor drives the gain to 0 -> use the prediction
        RMcal(q, 2 + il) = rm9(xh);
        if q == 1 && il == 2, a_ex = ah(1, :); b_ex = bh(1, :); end
    end
end
disp(array2table(round(RMcal, 3), 'RowNames', scn, 'VariableNames', matlab.lang.makeValidName(sys9)));
rr9 = x6 - yh;  fprintf('Healthy: slope of the true reading on its neighbour prediction = %.3f (1 if the prediction error is uncorrelated with the prediction); sd of the prediction error = %.2f\n', ...
                        sum(x6(:).*yh(:))/sum(yh(:).^2), std(rr9(:)));
figure(figopts{:}, 'Position', [100 100 1000 380]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; yyaxis left; plot(tt9, 1 - 0.15*u9, 'k--', tt9, a_ex, 'LineWidth', 1.1); ylabel('gain a'); ylim([0.7 1.2]);
yyaxis right; plot(tt9, 3*u9, '--', tt9, b_ex, 'LineWidth', 1.1); ylabel('offset b'); grid on; xlabel('t'); xline(t0, 'r:', 'fault');
title('Drift run: true (dashed) and estimated gain and offset, \lambda = 0.999');
nexttile; bar(RMcal); xticklabels({'drift', 'step bias', 'stuck-at', 'healthy'}); ylabel('RMSE of the delivered reading'); grid on;
legend(sys9, 'Location', 'northwest', 'FontSize', 7); title('Data quality, t = 6001...20000'); drawnow;
