%% my_figures_v6.m  (fast version)
% Baselines: rigid and com, one run each (at c = cList), 4-panel figures.
% Metamaterial: every Table I case (1-33) at its own omega*, 4-panel figure each.
%
% Needs on the path: chebdif.m, clencurt.m, redblue.m
% Needs toolboxes:   Robust Control Toolbox (mussv); Parallel Computing Toolbox optional.
% Sign convention: wall at y = -1, v = +Y*p. Passive wall has Re(Y) <= 0.
% Chain parameters and force scale from Lin et al. (2026), Sec. III.

clc; clear; close all;
disp('SCRIPT STARTED');
%% ========================= USER CHOICES =========================
kx = 12;   kz = 120;   N = 300;   R = 2000;
eddy  = 'eddyon';

% --- wall model ---
pnc.mode     = 'table';
pnc.caseIDs  = 1:33;                       % case 34 duplicates case 24
pnc.Nm       = 20;
pnc.Fscale   = 206*2*pi*186;               % panel area in wall units (about 2.41e5)
pnc.kratio   = 0.1;                        % 'consistent' mode only
pnc.cb       = 0.01;                       % 'consistent' mode only
pnc.k_table  = 5.6e4;
pnc.m_table  = 6.4e6;
pnc.kg_table = 1.4e6;
pnc.cb_table = 3.0e3;

% --- runs ---
opts.cList = 10;                           % baseline wave speed(s): rigid and com run once per value
                                           % (omega = c*kx = 120). Meta runs at each case's omega*.

% --- speed shortcuts ---
opts.reuseResults = true;                  % true: take meta runs from an earlier results.mat if the
                                           %       settings match, and solve only what is missing
                                           %       (here: just rigid and com, about 1 minute)
opts.reuseFile    = 'results.mat';         % file in outDir to reuse (your 99-run file)
opts.useParallel  = true;

% --- figures ---
opts.makeFigure  = true;
opts.figWalls    = {'rigid','com','meta'}; % 4-panel figures for these walls
opts.figIDs      = 'all';                  % meta cases to draw: 'all' or e.g. [10 12]
opts.showFigure  = false;                  % false = save PNGs only
opts.dpi         = 200;                    % 300 for the paper, 150 for quick looks
opts.savePNG     = true;
opts.saveCSV     = true;
opts.ymax        = 80;
opts.outDir      = 'SIOA_results';         % if this is in OneDrive, try e.g. 'C:\SIOA_results'

% --- checks (each runs, then stops the script) ---
opts.fscaleSweep = [];                     % e.g. pnc.Fscale*[0.1 0.3 1 3 10]
opts.convN       = [];                     % e.g. [150 200 300 400]
opts.checkU0     = false;

%% ========================= SETUP =========================
tbl = getTable();
dns = getDNS();
if isempty(which('redblue')), error('redblue.m is not on the path.'); end
if ~exist(opts.outDir,'dir'), mkdir(opts.outDir); end

%% ========================= BUILD RUN LIST =========================
tasks = struct('wall',{},'id',{},'c',{},'omega',{},'label',{});
for wl = {'rigid','com'}                    % baselines: once per c
    for c = opts.cList(:).'
        tk.wall = wl{1};  tk.id = NaN;  tk.c = c;  tk.omega = c*kx;
        if numel(opts.cList) == 1, tk.label = wl{1};
        else, tk.label = sprintf('%s_c%g', wl{1}, c); end
        tasks(end+1) = tk; %#ok<SAGROW>
    end
end
for id = pnc.caseIDs(:).'                   % metamaterial: every case at its omega*
    tk.wall = 'meta';  tk.id = id;  tk.omega = tbl(id,5)*R;  tk.c = tk.omega/kx;
    tk.label = sprintf('meta_case%02d', id);
    tasks(end+1) = tk; %#ok<SAGROW>
end
nT = numel(tasks);
fprintf('%d run(s) planned.\n', nT);

%% ========================= OPERATORS =========================
op = buildOperators(kx, kz, N, R, eddy, opts.checkU0);
yplus = (op.y + 1)*R;

%% ========================= FSCALE SWEEP =========================
if ~isempty(opts.fscaleSweep)
    cid = pnc.caseIDs(1);  om = tbl(cid,5)*R;
    base = struct('wall','rigid','id',cid,'c',om/kx,'omega',om,'label','rigid');
    mR = runOne(op, base, tbl, pnc, eddy);
    for fs = opts.fscaleSweep(:).'
        p = pnc;  p.Fscale = fs;
        tk = struct('wall','meta','id',cid,'c',om/kx,'omega',om,'label',sprintf('meta_Fs%g',fs));
        mm = runOne(op, tk, tbl, p, eddy);
        fprintf('Fscale = %9.2e   |Y| = %.3e   gain = %.4f   gain/rigid = %.3f\n', ...
                fs, abs(mm.Y), mm.gain, mm.gain/mR.gain);
    end
    return
end

%% ========================= CONVERGENCE CHECK =========================
if ~isempty(opts.convN)
    t1 = tasks(end);
    fprintf('\nGrid convergence for %s (omega = %.3f)\n', t1.label, t1.omega);
    for Nn = opts.convN(:).'
        opn = buildOperators(kx, kz, Nn, R, eddy, false);
        mn  = runOne(opn, t1, tbl, pnc, eddy);
        fprintf('N = %4d   gain = %.6e\n', Nn, mn.gain);
    end
    return
end

%% ========================= LOAD EARLIER RESULTS (optional) =========================
modes = cell(nT,1);
savedModes = {};
fn = fullfile(opts.outDir, opts.reuseFile);
if opts.reuseResults && exist(fn,'file')
    D = load(fn,'modes','cfg');
    c0 = D.cfg;
    same = c0.kx==kx && c0.kz==kz && c0.N==N && c0.R==R && strcmp(c0.eddy,eddy) && ...
           c0.pnc.Fscale==pnc.Fscale && c0.pnc.k_table==pnc.k_table && ...
           c0.pnc.m_table==pnc.m_table && c0.pnc.kg_table==pnc.kg_table && ...
           c0.pnc.cb_table==pnc.cb_table && c0.pnc.Nm==pnc.Nm;
    if same
        savedModes = D.modes;
        sl = cellfun(@(m) m.label, savedModes, 'UniformOutput', false);
        for i = 1:nT
            j = find(strcmp(sl, tasks(i).label), 1);
            if ~isempty(j) && abs(savedModes{j}.omega - tasks(i).omega) < 1e-9
                modes{i} = savedModes{j};
            end
        end
        fprintf('Reused %d of %d runs from %s.\n', sum(~cellfun(@isempty,modes)), nT, fn);
    else
        warning('Settings in %s differ from the current ones. Not reusing; solving everything.', fn);
    end
elseif opts.reuseResults
    fprintf('No %s found. Solving everything.\n', fn);
end

%% ========================= SOLVE WHAT IS MISSING =========================
todo = find(cellfun(@isempty, modes));
fprintf('%d run(s) to solve.\n', numel(todo));
if ~isempty(todo)
    nW = 0;
    if opts.useParallel
        try, pp = gcp; nW = pp.NumWorkers; catch, nW = 0; end
    end
    tmp = cell(numel(todo),1);
    tic;
    parfor (k = 1:numel(todo), nW)
        tmp{k} = runOne(op, tasks(todo(k)), tbl, pnc, eddy);
    end
    modes(todo) = tmp;
    fprintf('\nSolve time: %.1f s\n', toc);
end

%% ========================= SUMMARY =========================
label = cell(nT,1); wallOf = cell(nT,1);
idv = nan(nT,1); cc = zeros(nT,1); om = zeros(nT,1);
absY = nan(nT,1); reY = nan(nT,1); gn = zeros(nT,1); mu = zeros(nT,1); pk = zeros(nT,1);
for i = 1:nT
    m = modes{i};
    label{i} = m.label;  wallOf{i} = m.wall;  idv(i) = m.id;
    cc(i) = m.c;  om(i) = m.omega;
    if ~isempty(m.Y), absY(i) = abs(m.Y); reY(i) = real(m.Y); end
    gn(i) = m.gain;  mu(i) = max(abs(m.u));  pk(i) = max(abs(m.RSy))*1e5;
end
S = table(label, idv, cc, om, absY, reY, gn, mu, pk, ...
    'VariableNames', {'run','caseID','c','omega','absY','ReY','gain','maxU','peakRS'});
disp(S);

cfg = struct('kx',kx,'kz',kz,'N',N,'R',R,'eddy',eddy, ...
             'pnc',pnc,'opts',opts,'tbl',tbl,'yplus',yplus, ...
             'matlab',version,'date',datestr(now));
save(fullfile(opts.outDir,'results_fast.mat'),'modes','S','cfg','-v7.3');   % does not overwrite results.mat
if opts.saveCSV, writetable(S, fullfile(opts.outDir,'summary_fast.csv')); end

%% ========================= PER-CASE TABLE + COMPARISON PLOTS =========================
ids = pnc.caseIDs(:);  nC = numel(ids);
gM = nan(nC,1); yM = nan(nC,1); aM = nan(nC,1);
gR = nan(nC,1); gC = nan(nC,1);             % same-omega* baselines, only if found in the saved file
for k = 1:nC
    iM = find(strcmp(wallOf,'meta') & idv == ids(k), 1);
    gM(k) = gn(iM);  yM(k) = reY(iM);  aM(k) = absY(iM);
    for j = 1:numel(savedModes)
        s = savedModes{j};
        if s.id == ids(k) && strcmp(s.wall,'rigid'), gR(k) = s.gain; end
        if s.id == ids(k) && strcmp(s.wall,'com'),   gC(k) = s.gain; end
    end
end
gRb = gn(find(strcmp(wallOf,'rigid'),1));   % baseline gains at c = cList(1)
gCb = gn(find(strcmp(wallOf,'com'),1));
mdef = tbl(ids,2); kgdef = tbl(ids,3); wdef = tbl(ids,4); wstar = tbl(ids,5);
Tcase = table(ids, mdef, kgdef, wdef, wstar, gR, gC, gM, gM./gR, gM./gC, aM, yM, yM>0, ...
              dns(ids,2), dns(ids,3), ...
    'VariableNames', {'case','m_def_e6','kg_def_e4','omega_def','omega_star', ...
    'gain_rigid_at_ws','gain_com_at_ws','gain_meta','ratio_to_rigid','ratio_to_com', ...
    'absY_meta','ReY_meta','active','Am_DNS','dTauw_DNS_pct'});
disp(Tcase);
if opts.saveCSV, writetable(Tcase, fullfile(opts.outDir,'cases_summary_fast.csv')); end
fprintf('Baseline gains at c = %g: rigid = %.4f, com = %.4f\n', opts.cList(1), gRb, gCb);
if any(yM > 0), fprintf('NOTE: %d case(s) have an active meta wall.\n', sum(yM>0)); end

vis = iff(opts.showFigure,'on','off');
[ws, o] = sort(wstar);

figure('Visible',vis); hold on
if any(~isnan(gR)), plot(ws, gR(o), 'k--o', 'LineWidth',1.5, 'DisplayName','rigid (same \omega^*)'); end
if any(~isnan(gC)), plot(ws, gC(o), 'm--^', 'LineWidth',1.5, 'DisplayName','com (same \omega^*)'); end
plot(ws, gM(o), 'b-s', 'LineWidth',1.5, 'DisplayName','meta');
xl = [min(ws) max(ws)];
plot(xl, [gRb gRb], 'k:', 'LineWidth',1.2, 'DisplayName', sprintf('rigid baseline (c=%g)', opts.cList(1)));
plot(xl, [gCb gCb], 'm:', 'LineWidth',1.2, 'DisplayName', sprintf('com baseline (c=%g)', opts.cList(1)));
grid on; xlabel('\omega^*'); ylabel('gain'); legend('Location','best'); set(gca,'fontsize',16);
safePrint(gcf, fullfile(opts.outDir,'gain_vs_omegastar_fast.png'), opts.dpi);
if ~opts.showFigure, close(gcf); end

if any(~isnan(gR))
    figure('Visible',vis); hold on
    plot(ws, gM(o)./gR(o), 'b-s', 'LineWidth',1.5, 'DisplayName','meta / rigid');
    if any(~isnan(gC)), plot(ws, gM(o)./gC(o), 'r-o', 'LineWidth',1.5, 'DisplayName','meta / com'); end
    plot(xl, [1 1], 'k--', 'HandleVisibility','off');
    grid on; xlabel('\omega^*'); ylabel('gain ratio'); legend('Location','best'); set(gca,'fontsize',16);
    safePrint(gcf, fullfile(opts.outDir,'ratio_vs_omegastar_fast.png'), opts.dpi);
    if ~opts.showFigure, close(gcf); end
end

figure('Visible',vis);
scatter(dns(ids,3), gM, 60, wstar, 'filled'); hold on
cb = colorbar; cb.Label.String = '\omega^*';
grid on; xlabel('DNS  %\Delta\tau_w  (paper Table I)'); ylabel('SIOA gain (meta)');
for k = 1:nC, text(dns(ids(k),3), gM(k), sprintf(' %d', ids(k)), 'FontSize', 10); end
set(gca,'fontsize',16);
safePrint(gcf, fullfile(opts.outDir,'gain_vs_DNSdrag_fast.png'), opts.dpi);
if ~opts.showFigure, close(gcf); end

%% ========================= 4-PANEL FIGURES =========================
if opts.makeFigure
    nFig = 0;  tF = tic;
    for i = 1:nT
        if wantFig(modes{i}.id, modes{i}.wall, opts.figIDs, opts.figWalls)
            plotRun(modes{i}, cfg, opts);
            nFig = nFig + 1;
            fprintf('Figure %d saved: %s (%.0f s)\n', nFig, modes{i}.label, toc(tF));
        end
    end
    fprintf('%d 4-panel figure(s) saved in %s\n', nFig, opts.outDir);
end

%% ========================================================================
%  LOCAL FUNCTIONS
%  ========================================================================
function out = iff(cond, a, b)
    if cond, out = a; else, out = b; end
end

function safePrint(fig, fname, dpi)
% Retry if the file is locked (viewer open, OneDrive sync); else save under a new name.
    for attempt = 1:5
        try
            print(fig, fname, '-dpng', ['-r' num2str(dpi)]);
            return
        catch
            pause(1);
        end
    end
    [p, n, e] = fileparts(fname);
    alt = fullfile(p, [n '_new' e]);
    warning('Could not write %s (locked?). Saving as %s instead.', fname, alt);
    print(fig, alt, '-dpng', ['-r' num2str(dpi)]);
end

function tf = wantFig(id, wall, figIDs, figWalls)
    if ~any(strcmp(wall, figWalls)), tf = false; return; end
    if isnan(id), tf = true; return; end
    if ischar(figIDs) || isstring(figIDs)
        tf = strcmpi(figIDs,'all');
    else
        tf = ismember(id, figIDs);
    end
end

function tbl = getTable()
% [ID, m_def x1e-6, k_g,def x1e-4, omega_def, omega*]   (Table I). Case 34 = case 24.
tbl = [ 1  4.504  0.568  0.1155 0.1845;   2  5.341  2.981  0.1256 0.1737;
        3  6.178  0.568  0.0987 0.1424;   4  6.178  5.395  0.1325 0.1731;
        5  7.014  2.981  0.1096 0.1469;   6  7.014  7.808  0.1375 0.1728;
        7  7.851  0.568  0.0876 0.1218;   8  7.851  5.395  0.1175 0.1505;
        9  7.851 10.222  0.1413 0.1731;  10  8.687  2.981  0.0985 0.1272;
       11  8.687  7.808  0.1235 0.1522;  12  8.687 12.635  0.1443 0.1720;
       13  9.524  0.568  0.0795 0.0994;  14  9.524  5.395  0.1067 0.1334;
       15  9.524 10.222  0.1283 0.1540;  16  9.524 15.049  0.1467 0.1731;
       17 11.197  0.568  0.0734 0.0887;  18 11.197 10.222  0.1183 0.1397;
       19 11.197 15.049  0.1353 0.1576;  20 11.197 19.876  0.1504 0.1709;
       21 12.033  2.981  0.0837 0.0985;  22 12.033  7.808  0.1050 0.1254;
       23 12.033 12.635  0.1226 0.1433;  24 12.033 17.462  0.1380 0.1585;
       25 12.870  0.568  0.0684 0.0842;  26 12.870  5.395  0.0918 0.1111;
       27 12.870 10.222  0.1104 0.1299;  28 12.870 15.049  0.1262 0.1451;
       29 12.870 19.876  0.1403 0.1594;  30 10.360  2.981  0.0902 0.1075;
       31 10.360  7.808  0.1131 0.1370;  32 10.360 12.635  0.1321 0.1558;
       33 10.360 17.462  0.1487 0.1764;  34 12.033 17.462  0.1380 0.1585];
end

function d = getDNS()
% [ID, A_m+, %dTau_w]   DNS results, Table I of the paper
d = [ 1 2.286  19.07;   2 1.994  17.05;   3 0.936  -0.19;   4 2.230  19.10;
      5 0.929  -0.12;   6 2.165  17.99;   7 0.581  -0.85;   8 1.238   1.04;
      9 2.243  17.31;  10 0.514  -1.83;  11 1.117   0.47;  12 2.245  18.28;
     13 0.412  -0.74;  14 0.707  -0.78;  15 1.410   2.00;  16 2.331  17.46;
     17 0.436  -0.37;  18 0.480  -1.00;  19 1.292   1.92;  20 2.155  15.92;
     21 0.426  -1.03;  22 0.679  -1.22;  23 0.926  -0.74;  24 1.409   3.62;
     25 0.287  -0.30;  26 0.373  -0.46;  27 0.633  -1.15;  28 1.011  -0.55;
     29 1.289   2.31;  30 0.419  -0.69;  31 0.862  -0.91;  32 1.335   3.31;
     33 1.885  10.31;  34 1.409   3.62];
end

function nu = nuTfun(y, R)
kappa = 0.426;  alpha = 25.4;
nu = 0.5*(1 + (kappa*R/3*(2*(y+1)-(y+1).^2).*(3-4*(y+1)+2*(y+1).^2) ...
     .*(1-exp((abs(y)-1)*R/alpha))).^2).^0.5 + 0.5;
end

function Y = getWallAdmittance(wall, eddy, omega, R, pnc, tbl)
    if strcmp(wall,'rigid'), Y = []; return; end
    Cm = 2;
    switch eddy
        case 'eddyoff', Cd = -3.030303e-01;  Ck = 2.885859e+04;
        case 'eddyon',  Cd =  9.090909e-01;  Ck = 2.893939e+04;
        otherwise, error('Unknown eddy option: %s', eddy);
    end
    Ycom = 1i*omega/(Ck - omega^2*Cm - 1i*omega*Cd);

    if strcmp(wall,'com')
        Y = Ycom;
    else
        Nm = pnc.Nm;
        coupled = strcmp(wall,'meta');
        switch pnc.mode
            case 'consistent'
                w = omega;  mdef = Cm;  cdef = Cd;  m = Cm;
                k = coupled*pnc.kratio*Ck;
                kg = Ck;    kgdef = Ck - k;     cb = pnc.cb;
            case 'table'
                id = pnc.caseID;
                if ~isscalar(id) || id < 1 || id > size(tbl,1) || id ~= round(id)
                    error('pnc.caseID must be an integer between 1 and %d.', size(tbl,1));
                end
                w     = omega/R;
                mdef  = tbl(id,2)*1e6;
                kgdef = tbl(id,3)*1e4;
                k     = coupled*pnc.k_table;
                m     = pnc.m_table;  kg = pnc.kg_table;
                cb    = pnc.cb_table; cdef = cb;
            otherwise
                error('Unknown pnc.mode: %s', pnc.mode);
        end
        M = m*eye(Nm);   M(1,1) = mdef;
        C = cb*eye(Nm);  C(1,1) = cdef;
        K = (2*k + kg)*eye(Nm) - k*diag(ones(Nm-1,1),1) - k*diag(ones(Nm-1,1),-1);
        K(1,1)   = k + kgdef;
        K(Nm,Nm) = k + kg;
        F  = zeros(Nm,1);  F(1) = -pnc.Fscale;
        yv = (K - w^2*M - 1i*w*C) \ F;
        Y  = -1i*w*yv(1);
        fprintf('%s: Y = %.4e %+.4ei,  |Y|/|Y_com| = %.3g\n', wall, real(Y), imag(Y), abs(Y)/abs(Ycom));
    end
    if real(Y) > 0
        fprintf('  WARNING: Re(Y) = %.3e > 0 -> ACTIVE wall in this sign convention.\n', real(Y));
    end
end

function op = buildOperators(kx, kz, N, R, eddy, checkU0)
    I = eye(N);
    [y, DM] = chebdif(N, 2);
    D1 = DM(:,:,1);  D2 = DM(:,:,2);
    grd  = [1i*kx*I; D1; 1i*kz*I];
    lplc = D2 - (kx^2 + kz^2)*I;
    nuT0 = nuTfun(y, R);
    nuT1 = D1*nuT0;
    U1   = R*(-y)./nuT0;
    Dint = D1;  Dint(N,:) = 0;  Dint(N,N) = 1;
    rhs  = U1;  rhs(N) = 0;
    U0   = Dint \ rhs;
    if checkU0
        DUDy = @(s) R*(-s)./nuTfun(s, R);
        U0ref = zeros(N,1);
        for j = 1:N, U0ref(j) = integral(DUDy, -1, y(j)); end
        fprintf('U0 check: max|U0 - integral| = %.2e\n', max(abs(U0-U0ref)));
    end
    if strcmp(eddy,'eddyoff')
        A11 = -1i*kx*diag(U0) + lplc/R;
        A = [A11,       -diag(U1),   zeros(N),  -1i*kx*I;
             zeros(N),   A11,        zeros(N),  -D1;
             zeros(N),   zeros(N),   A11,       -1i*kz*I;
             1i*kx*I,    D1,         1i*kz*I,    zeros(N)];
    else
        A11 = -1i*kx*diag(U0) + diag(nuT0)*lplc/R + diag(nuT1)*D1/R;
        A = [A11,       -diag(U1) + 1i*kx*diag(nuT1)/R,  zeros(N),  -1i*kx*I;
             zeros(N),   A11 + diag(nuT1)*D1/R,          zeros(N),  -D1;
             zeros(N),   1i*kz*diag(nuT1)/R,             A11,       -1i*kz*I;
             1i*kx*I,    D1,                             1i*kz*I,    zeros(N)];
    end
    [~, wq] = clencurt(N-1);
    Wh    = blkdiag(diag(wq.^0.5), diag(wq.^0.5), diag(wq.^0.5));
    Whinv = blkdiag(diag(wq.^(-0.5)), diag(wq.^(-0.5)), diag(wq.^(-0.5)));
    op.N = N;  op.y = y;  op.kx = kx;  op.kz = kz;  op.R = R;  op.eddy = eddy;
    op.A0 = A;
    op.B0 = [eye(3*N); zeros(N,3*N)] * Whinv;
    op.C  = blkdiag(Wh,Wh,Wh) * [blkdiag(grd,grd,grd), zeros(9*N,N)];
    op.E0 = blkdiag(eye(3*N), zeros(N));
    op.Wm12 = diag(wq.^(-0.5));
    op.Zp = R*(-1)/nuTfun( 1, R);
    op.Zm = R*( 1)/nuTfun(-1, R);
    op.BlockStructure = [N,3*N; N,3*N; N,3*N];
end

function [A, B, E] = applyWallBC(op, wall, Y)
    N = op.N;  A = op.A0;  B = op.B0;  E = op.E0;
    wRows = [2*N+1, 3*N];
    if strcmp(wall,'rigid')
        rows = [1, N, N+1, 2*N, wRows];
        A(rows,:) = 0;
        A(sub2ind(size(A), rows, rows)) = 1;
        B(rows,:) = 0;
        E(rows,:) = 0;
    else
        A(1,:) = [zeros(1,3*N), Y*op.Zp,  zeros(1,N-1)];
        A(N,:) = [zeros(1,4*N-1), -Y*op.Zm];
        B([1 N],:) = 0;
        A(N+1,:) = [zeros(1,N), 1, zeros(1,2*N-1), Y, zeros(1,N-1)];
        A(2*N,:) = [zeros(1,2*N-1), 1, zeros(1,2*N-1), -Y];
        B([N+1 2*N],:) = 0;
        E([N+1 2*N],:) = 0;
        A(wRows,:) = 0;
        A(sub2ind(size(A), wRows, wRows)) = 1;
        B(wRows,:) = 0;
        E(wRows,:) = 0;
    end
end

function s = solveMode(op, A, B, E, omega)
    N  = op.N;
    Rs = (-1i*omega*E - A) \ B;
    Mp = op.C * Rs;
    [bound, muinfo] = mussv(Mp, op.BlockStructure, 'Uf');
    gain = bound(1,1);
    [~, VS, ~] = mussvextract(muinfo);
    Dl = VS.DLeft;  Dr = VS.DRight;
    H  = Dl * Mp / Dr;
    [U, ~, V] = svd(H, 'econ');
    Uun = Dl \ U(:,1);
    s.u = op.Wm12 * Uun(1:N)       / (1i*op.kx);
    s.v = op.Wm12 * Uun(3*N+1:4*N) / (1i*op.kx);
    s.w = op.Wm12 * Uun(6*N+1:7*N) / (1i*op.kx);
    uvwp = Rs * (Dr \ V(:,1));
    s.p  = uvwp(3*N+1:4*N) / gain;
    s.RSy  = real(conj(s.u) .* s.v);
    s.gain = gain;
end

function m = runOne(op, tk, tbl, pnc, eddy)
    pncRun = pnc;
    if ~isnan(tk.id), pncRun.caseID = tk.id; end
    fprintf('\n=== %s | omega = %.3f (c = %.3f) ===\n', tk.label, tk.omega, tk.c);
    Y = getWallAdmittance(tk.wall, eddy, tk.omega, op.R, pncRun, tbl);
    [A, B, E] = applyWallBC(op, tk.wall, Y);
    m = solveMode(op, A, B, E, tk.omega);
    m.Y = Y;  m.label = tk.label;  m.wall = tk.wall;  m.id = tk.id;
    m.omega = tk.omega;  m.c = tk.c;
    fprintf('%s: gain = %.6e\n', tk.label, m.gain);
end

function [phasemove, fig1max, fig2max, t0] = plotSettings(wall, eddy, T)
% 'meta' reuses the 'com' values (not calibrated for it).
    base = wall;
    if any(strcmp(wall,{'meta','defect'})), base = 'com'; end
    fig1max = 0.04;
    switch [base,'_',eddy]
        case 'rigid_eddyoff', phasemove = 5;   fig2max = 10; t0 = 0;
        case 'rigid_eddyon',  phasemove = 6;   fig2max = 4;  t0 = 0.2*T;
        case 'com_eddyoff',   phasemove = 1.9; fig2max = 4;  t0 = 0;
        case 'com_eddyon',    phasemove = 2.3; fig2max = 4;  t0 = 0.94*T;
        otherwise, error('No plot settings for %s / %s', wall, eddy);
    end
end

function ph = wrapPhase(q, shift)
    ph = mod(angle(q) + pi + shift, 2*pi);
end

function plotRun(m, cfg, opts)
    kx = cfg.kx;  kz = cfg.kz;  R = cfg.R;  yplus = cfg.yplus;
    u = m.u;  v = m.v;  w = m.w;  RSy = m.RSy;
    omega = m.omega;  T = 2*pi/omega;
    [phasemove, fig1max, fig2max, t0] = plotSettings(m.wall, cfg.eddy, T);
    ymax = opts.ymax;  fontn = 24;

    figure('Visible', iff(opts.showFigure,'on','off'));
    set(gcf, 'unit','centimeters', 'position',[2 10 36.5 11.5]);
    sgtitle(sprintf('%s,  c = %.3g,  gain = %.4g', strrep(m.label,'_','\_'), m.c, m.gain));

    subplot(1,4,1);
    plot(abs(u),   yplus, 'k',  'LineWidth', 2); hold on
    plot(abs(v)*5, yplus, '--r','LineWidth', 2);
    plot(abs(w)*5, yplus, ':b', 'LineWidth', 2);
    grid on; axis([0, fig1max, 0, ymax]);
    legend('$\hat{u}$','$\hat{v}$','$\hat{w}$','Interpreter','latex');
    xlabel('$|\widehat{u}|,5|\widehat{v}|,5|\widehat{w}|$','Interpreter','latex');
    ylabel('$y^+$','Interpreter','latex');
    set(gca,'unit','centimeters','position',[3 3 5 7],'fontsize',fontn,'fontname','Times');

    subplot(1,4,2);
    plot(wrapPhase(u,phasemove)/(2*pi), yplus, 'k',  'LineWidth', 2); hold on
    plot(wrapPhase(v,phasemove)/(2*pi), yplus, '--r','LineWidth', 2);
    plot(wrapPhase(w,phasemove)/(2*pi), yplus, ':b', 'LineWidth', 2);
    grid on; axis([0, 1, 0, ymax]);
    xlabel('$(\angle{\widehat{\textbf{u}}})/2\pi$','Interpreter','latex');
    ylabel('$y^+$','Interpreter','latex');
    set(gca,'unit','centimeters','position',[11 3 5 7],'fontsize',fontn,'fontname','Times');

    subplot(1,4,3);
    plot(-real(RSy)*100000, yplus, 'k', 'LineWidth', 2);
    grid on; axis([-fig2max, fig2max, 0, ymax]);
    xlabel('$-{\rm Re}(\hat{u}^\ast \hat{v})$','Interpreter','latex');
    ylabel('$y^+$','Interpreter','latex');
    set(gca,'unit','centimeters','position',[19 3 5 7],'fontsize',fontn,'fontname','Times');

    subplot(1,4,4);
    lambda_z = 2*pi/kz;
    z = linspace(0, lambda_z, 20);
    phase_xt = exp(1i*(kx*0 - omega*t0));
    v_yz =  real(v*phase_xt) * cos(kz*z);
    w_yz = -imag(w*phase_xt) * sin(kz*z);
    pcolor(z*R, yplus, v_yz); shading interp
    axis([0, lambda_z*R, -inf, ymax]);
    colormap(redblue);
    h = colorbar; h.Title.String = '$v$'; h.Title.Interpreter = 'latex'; h.Title.FontSize = fontn;
    set(gca,'Layer','top');
    if ~strcmp(m.wall,'rigid')
        set(gca,'unit','centimeters','position',[27 2.6 6 7.45],'fontsize',fontn,'fontname','Times');
    else
        set(gca,'unit','centimeters','position',[27 3 6 7],'fontsize',fontn,'fontname','Times');
    end
    xlabel('${z^+}$','Interpreter','latex');
    ylabel('${y^+}$','Interpreter','latex');
    grid on; hold on
    quiver(z*R, yplus, w_yz, v_yz, 0.6, 'Color','k','LineWidth',0.7);

    if opts.savePNG
        folder = fullfile(opts.outDir, [cfg.eddy '_' m.label]);
        if ~exist(folder,'dir'), mkdir(folder); end
        fname = fullfile(folder, sprintf('uvw_RS_kx=%g_kz=%g_c=%g', kx, kz, m.c));
        safePrint(gcf, [fname '.png'], opts.dpi);
    end
    if ~opts.showFigure, close(gcf); end
end
