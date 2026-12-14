% rigidity_probe.m
% Experiment 3: rigidity probes of flat gudeco tensors G = G_S/n
% (||G||_sigma = 1/n exactly, by the norm identity of Proposition 2.5).
% Part A (Table 5.3): hiding directions in H(U,V) for the configurations
%   (2,2): all-positive / checkerboard / mixed;  (3,2): all+ / checker;
%   (4,2): all+;  (2,3): all+ / checker;  (3,3): all+ / checker.
%   For each: measured dim H (compare the lower bound of Lemma 4.4), max
%   relative gain n*||G+tE||_sigma - 1 over up to 6 random hiding directions
%   at t in {0.003,0.01,0.03,0.1,0.3}, and the log-log slope in t.
% Part A' (Table 5.3, row "(2,2) stripe"): the same protocol for the stripe
%   pattern S = [1 -1; 1 -1]. At n = 2 the hiding space is one-dimensional and
%   the gain does not depend on the (U,V) draw, so this row is deterministic.
%   The random stream is saved and restored around the block, so that Parts B
%   and C (and hence every other entry of Table 5.3) are unaffected.
% Part B (flat family, Theorem 4.9): (2,2) checkerboard structured direction W
%   with ||W||_F = 1, threshold scan t in {0.5,1,1.5,2,3,5} (gain = max{1,t}-1);
%   (3,2) checkerboard four mixed-parity structured directions
%   W = 2 (u_a . u_b) o (v_c . v_e), t in {0.3,0.667,1.0}
%   (gain = max{1,3t/2}-1).
% Part C (thresholds d>=3, Theorem 4.5): flatness threshold of one random
%   hiding direction at (2,3) and (3,3), t in {0.3,0.5,0.7,1.0,1.5}.
% Output: results_rigidity_probe.txt
clear; clc;
rng(20261107);
fid = fopen('results_rigidity_probe.txt', 'w');
fprintf(fid, 'Rigidity probes of flat gudeco tensors, rng seed 20261107\r\n');
fprintf(fid, 'G = G_S/n, ||G||_sigma = 1/n; gain = n*||G+tE||_sigma - 1\r\n\r\n');

tB = [0.003 0.01 0.03 0.1 0.3];
ndir = 6;

%% ---------------- Part A ----------------
fprintf(fid, 'Part A: hiding directions (dim H, max gain at t=0.3, log-log slope)\r\n');
cfgs = {2,2,1; 2,2,2; 2,2,3; 3,2,1; 3,2,2; 4,2,1; 2,3,1; 2,3,2; 3,3,1; 3,3,2};
for cf = 1:size(cfgs,1)
    n = cfgs{cf,1}; d = cfgs{cf,2}; pk = cfgs{cf,3};
    [U,~] = qr(randn(n)); [V,~] = qr(randn(n));
    S = signten(n, pk);
    G = buildflat(U,V,S,d,n); c = 1/n;
    P = psbasemat(d,n);
    B = spanmat(U,V,d,n);
    Bps = P'*B;
    Hw = null(Bps');
    dimH = size(Hw,2);
    fprintf(fid, '(n=%d,d=%d,pat%d) dimPS=%d dimH=%d\r\n', ...
        n, d, pk, size(P,2), dimH);
    fprintf('PartA (n=%d,d=%d,pat%d): dimH=%d\n', n, d, pk, dimH);
    if dimH == 0, continue; end
    maxg03 = 0; slopes = [];
    for diri = 1:min(ndir,dimH)
        ew = Hw*randn(dimH,1); ew = ew/norm(ew);
        E0 = reshape(P*ew, repmat(n,1,2*d));
        gv = zeros(numel(tB),1);
        for ti = 1:numel(tB)
            lam = hopmgen(G + tB(ti)*E0, 2*d, n, 100, 500, 1e-12, U, V);
            gv(ti) = abs(lam)/c - 1;
        end
        maxg03 = max(maxg03, gv(end));
        if max(gv) < 1e-9
            fprintf(fid, '  dir %d: gains %s FLAT\r\n', diri, sprintf('%.2e ', gv));
        else
            pos = gv > 1e-9;
            if sum(pos) >= 3
                tp = tB(pos); gp = gv(pos);
                sl = polyfit(log(tp(:)), log(gp(:)), 1); sl = sl(1);
                slopes = [slopes; sl]; %#ok<AGROW>
            else
                sl = NaN;
            end
            fprintf(fid, '  dir %d: gains %s slope %.2f\r\n', ...
                diri, sprintf('%.2e ', gv), sl);
        end
    end
    if isempty(slopes)
        fprintf(fid, '  SUMMARY (n=%d,d=%d,pat%d): max gain at t=0.3 = %.2e ; flat\r\n', ...
            n, d, pk, maxg03);
    else
        fprintf(fid, '  SUMMARY (n=%d,d=%d,pat%d): max gain at t=0.3 = %.2e ; mean slope %.2f\r\n', ...
            n, d, pk, maxg03, mean(slopes));
    end
end

%% ---------------- Part A' : stripe pattern at (2,2) ----------------
% Supplies the row "(2,2) stripe" of Table 5.3. At n = 2 the hiding space is
% one-dimensional and the measured gain does not depend on the draw of (U,V),
% so this row contains no randomness. The stream is saved and restored around
% the block so that Parts B and C reproduce their original values.
rngstate = rng;
n = 2; d = 2;
S = signten(n, 4);
[U,~] = qr(randn(n)); [V,~] = qr(randn(n));
G = buildflat(U,V,S,d,n); c = 1/n;
P = psbasemat(d,n); B = spanmat(U,V,d,n);
Hw = null((P'*B)');
dimH = size(Hw,2);
fprintf(fid, 'Part A'' (stripe): dimH=%d\r\n', dimH);
maxg03 = 0; slopes = [];
for diri = 1:min(ndir,dimH)
    ew = Hw*randn(dimH,1); ew = ew/norm(ew);
    E0 = reshape(P*ew, repmat(n,1,2*d));
    gv = zeros(numel(tB),1);
    for ti = 1:numel(tB)
        lam = hopmgen(G + tB(ti)*E0, 2*d, n, 100, 500, 1e-12, U, V);
        gv(ti) = abs(lam)/c - 1;
    end
    maxg03 = max(maxg03, gv(end));
    pos = gv > 1e-9;
    if sum(pos) >= 3
        tp = tB(pos); gp = gv(pos);
        sl = polyfit(log(tp(:)), log(gp(:)), 1); sl = sl(1);
        slopes = [slopes; sl]; %#ok<AGROW>
        fprintf(fid, '  dir %d: gains %s slope %.2f\r\n', diri, sprintf('%.2e ', gv), sl);
    else
        fprintf(fid, '  dir %d: gains %s FLAT\r\n', diri, sprintf('%.2e ', gv));
    end
end
if isempty(slopes)
    fprintf(fid, '  SUMMARY (n=%d,d=%d,stripe): max gain at t=0.3 = %.2e ; flat\r\n', n, d, maxg03);
else
    fprintf(fid, '  SUMMARY (n=%d,d=%d,stripe): max gain at t=0.3 = %.2e ; mean slope %.2f\r\n', ...
        n, d, maxg03, mean(slopes));
end
fprintf('PartA'' (2,2,stripe): max gain at t=0.3 = %.2e\n', maxg03);
rng(rngstate);

%% ---------------- Part B ----------------
fprintf(fid, '\r\nPart B: structured flat-family directions\r\n');
% B1: checkerboard at (2,2), structured W, ||W||_F = 1
n = 2; d = 2;
[Q1, R1] = qr(randn(n)); U = Q1*diag(sign(diag(R1)));
[Q2, R2] = qr(randn(n)); V = Q2*diag(sign(diag(R2)));
S = checker(n);
G = buildflat(U,V,S,d,n); c = 1/n;
Wa = 0.5*(U(:,1)*U(:,2)' + U(:,2)*U(:,1)');
Wb = 0.5*(V(:,1)*V(:,2)' + V(:,2)*V(:,1)');
W = 2*reshape(kron(Wb(:), Wa(:)), [n n n n]);
fprintf(fid, 'B1 (n=2,d=2) checkerboard: ||W||_F = %.12f\r\n', norm(W(:)));
tv = [0.5 1.0 1.5 2.0 3.0 5.0];
for ti = 1:numel(tv)
    t = tv(ti);
    lam = hopmgen(G + t*W, 2*d, n, 100, 500, 1e-12, U, V);
    gain = abs(lam)/c - 1;
    fprintf(fid, '  t=%.1f: gain=%.2e predicted(max{1,t}-1)=%.2e\r\n', ...
        t, gain, max(1,t)-1);
end
fprintf('PartB B1 done\n');
% B2: checkerboard at (3,2), four mixed-parity structured directions
n = 3; d = 2;
[Q1, R1] = qr(randn(n)); U = Q1*diag(sign(diag(R1)));
[Q2, R2] = qr(randn(n)); V = Q2*diag(sign(diag(R2)));
S = checker(n);
G = buildflat(U,V,S,d,n); c = 1/n;
fprintf(fid, 'B2 (n=3,d=2) checkerboard: mixed-parity pairs (a,b),(c,d) with a+b, c+d odd\r\n');
tv = [0.3 0.667 1.0];
for a = 1:n-1
    for b = a+1:n
        if mod(a+b,2) == 0, continue; end
        Wx = symcross(U(:,a), U(:,b), n, d);
        for cc2 = 1:n-1
            for dd = cc2+1:n
                if mod(cc2+dd,2) == 0, continue; end
                Wy = symcross(V(:,cc2), V(:,dd), n, d);
                Wt = 2*reshape(kron(Wy(:), Wx(:)), repmat(n,1,2*d));
                fprintf(fid, '  (%d,%d)x(%d,%d): ||W||_F = %.6f\r\n', ...
                    a, b, cc2, dd, norm(Wt(:)));
                for ti = 1:numel(tv)
                    t = tv(ti);
                    lam = hopmgen(G + t*Wt, 2*d, n, 100, 500, 1e-12, U, V);
                    gain = abs(lam)/c - 1;
                    fprintf(fid, '    t=%.3f: gain=%.2e predicted(max{1,3t/2}-1)=%.2e\r\n', ...
                        t, gain, max(1, 3*t/2)-1);
                end
            end
        end
    end
end
fprintf('PartB B2 done\n');

%% ---------------- Part C ----------------
fprintf(fid, '\r\nPart C: flatness thresholds for d>=3 (one random hiding direction)\r\n');
scanlist = {2,3,1; 3,3,1};
tscan = [0.3 0.5 0.7 1.0 1.5];
for k = 1:size(scanlist,1)
    n = scanlist{k,1}; d = scanlist{k,2};
    [U,~] = qr(randn(n)); [V,~] = qr(randn(n));
    S = ones(n);
    G = buildflat(U,V,S,d,n); c = 1/n;
    P = psbasemat(d,n); B = spanmat(U,V,d,n);
    Hw = null((P'*B)');
    dimH = size(Hw,2);
    if dimH == 0
        fprintf(fid, 'C (n=%d,d=%d): dimH=0, skipped\r\n', n, d);
        continue
    end
    ew = Hw*randn(dimH,1); ew = ew/norm(ew);
    E0 = reshape(P*ew, repmat(n,1,2*d));
    gv = zeros(numel(tscan),1);
    for ti = 1:numel(tscan)
        lam = hopmgen(G + tscan(ti)*E0, 2*d, n, 100, 500, 1e-12, U, V);
        gv(ti) = abs(lam)/c - 1;
    end
    fprintf(fid, 'C (n=%d,d=%d) t=%s\r\n      gains=%s\r\n', ...
        n, d, sprintf('%.2f ', tscan), sprintf('%.2e ', gv));
    fprintf('PartC (%d,%d) done\n', n, d);
end
fclose(fid);
disp('rigidity_probe done');

% ------------------------- local functions -------------------------
function S = signten(n, pk)
% Sign patterns of Sections 4 and 5.
%   pk = 1  all-positive, S = 1*1'
%   pk = 2  checkerboard, S_ij = (-1)^(i+j)  (rank one with nonconstant factors)
%   pk = 3  mixed [1 1; 1 -1]        (n = 2 only)
%   pk = 4  stripe [1 -1; 1 -1]      (n = 2 only)
switch pk
    case 1
        S = ones(n);
    case 2
        S = checker(n);
    case 3
        S = [1 1; 1 -1];
    case 4
        S = [1 -1; 1 -1];
    otherwise
        error('unknown pattern %d', pk);
end
end

function S = checker(n)
S = ones(n);
for i = 1:n
    for j = 1:n
        if mod(i+j,2) == 1, S(i,j) = -1; end
    end
end
end

function kv = kronv(x, d)
kv = 1;
for s = 1:d
    kv = kron(kv, x);
end
end

function T = psrankone(u, v, d, n)
vu = kronv(u, d); vv = kronv(v, d);
T = reshape(kron(vv, vu), repmat(n,1,2*d));
end

function T = buildflat(U,V,S,d,n)
T = zeros(repmat(n,1,2*d));
for i = 1:n
    for j = 1:n
        om = psrankone(U(:,i),V(:,j),d,n);
        T = T + S(i,j)*om;
    end
end
T = T/n;
end

function W = gridmat(U,V,d,n)
N = n^(2*d); W = zeros(N, n*n); k = 0;
for i = 1:n
    for j = 1:n
        k = k+1; om = psrankone(U(:,i),V(:,j),d,n);
        W(:,k) = om(:);
    end
end
end

function C = combsrep(n,d)
ck = nchoosek(1:n+d-1, d);
C = ck - (0:d-1);
end

function t = symtens(alpha, n, d)
t = zeros(repmat(n,1,d));
up = unique(perms(alpha), 'rows');
for k = 1:size(up,1)
    lin = up(k,1);
    for q = 2:d, lin = (lin-1)*n + up(k,q); end
    t(lin) = t(lin) + 1;
end
end

function P = psbasemat(d,n)
mis = combsrep(n,d); m = size(mis,1);
Bs = zeros(n^d, m);
for a = 1:m
    t = symtens(mis(a,:), n, d);
    Bs(:,a) = t(:)/norm(t(:));
end
N = n^(2*d);
P = zeros(N, m*m); k = 0;
for a = 1:m
    for b = 1:m
        k = k+1; P(:,k) = kron(Bs(:,b), Bs(:,a));
    end
end
end

function A = tangblock(u, k, n, d)
% sum over slots s of (e_k in slot s, u in the other d-1 slots)
A = zeros(repmat(n,1,d));
if d == 1
    A(k) = 1; return
end
OT = combsall(n, d-1);
for s = 1:d
    for r = 1:size(OT,1)
        tup = zeros(1,d); c = 1;
        for q = 1:d
            if q == s, tup(q) = k; else, tup(q) = OT(r,c); c = c+1; end
        end
        val = 1;
        for q = 1:d
            if q ~= s, val = val*u(tup(q)); end
        end
        lin = tup(1);
        for q = 2:d, lin = (lin-1)*n + tup(q); end
        A(lin) = A(lin) + val;
    end
end
end

function OT = combsall(n, q)
OT = zeros(n^q, q);
for r = 0:n^q-1
    v = r;
    for c = q:-1:1
        OT(r+1,c) = mod(v, n) + 1; v = floor(v/n);
    end
end
end

function B = spanmat(U,V,d,n)
W = gridmat(U,V,d,n);
TT = [];
for i = 1:n
    ui = reshape(kronv(U(:,i), d), repmat(n,1,d));
    for j = 1:n
        vj = reshape(kronv(V(:,j), d), repmat(n,1,d));
        for k = 1:n
            Ax = tangblock(U(:,i), k, n, d);
            e = reshape(kron(vj(:), Ax(:)), repmat(n,1,2*d));
            TT = [TT, e(:)]; %#ok<AGROW>
            Ay = tangblock(V(:,j), k, n, d);
            f = reshape(kron(Ay(:), ui(:)), repmat(n,1,2*d));
            TT = [TT, f(:)]; %#ok<AGROW>
        end
    end
end
B = [W, TT];
end

function Wx = symcross(ua, ub, n, d)
% symmetrized outer product (u_a . u_b) for d = 2 blocks
if d ~= 2, error('symcross implemented for d=2 only'); end
A = zeros(n,n);
for i = 1:n
    for j = 1:n
        A(i,j) = 0.5*(ua(i)*ub(j) + ub(i)*ua(j));
    end
end
Wx = A;
end

function [lam, V] = hopmgen(T, D, n, nstart, maxit, tol, grdU, grdV)
% Multi-start alternating higher-order power method for the spectral norm of
% a general real order-D tensor with all modes of size n.
% The initial points include the grid points (grdU(:,i), grdV(:,j)) for all
% i,j, followed by nstart random starts, so that a flat (spectral-norm-1)
% perturbed tensor is certified at the grid value and cannot be read off a
% lower local maximum.
best = NaN; bv = [];
nn = n*n;
for s = 1:nstart + nn
    V = cell(D,1);
    if s <= nn
        i = ceil(s/n); j = mod(s-1,n)+1;
        dd = D/2;
        for k = 1:dd
            V{k} = grdU(:,i) / norm(grdU(:,i));
        end
        for k = dd+1:D
            V{k} = grdV(:,j) / norm(grdV(:,j));
        end
    else
        for k = 1:D
            v = randn(n,1); V{k} = v / norm(v);
        end
    end
    lamold = 0;
    for it = 1:maxit
        for k = 1:D
            rest = setdiff(1:D, k);
            Ts = reshape(permute(T, [k, rest]), [n, n^(D-1)]);
            kv = 1;
            for q = D-1:-1:1
                kv = kron(kv, V{rest(q)});
            end
            g = Ts * kv;
            ng = norm(g);
            if ng < 1e-14
                break;
            end
            V{k} = g / ng;
        end
        lam = 1;
        for k = D:-1:1
            lam = kron(lam, V{k});
        end
        lam = lam' * T(:);
        if abs(lam - lamold) <= tol * max(1, abs(lamold))
            lamold = lam;
            break;
        end
        lamold = lam;
    end
    if isnan(best) || abs(lamold) > abs(best)
        best = lamold; bv = V;
    end
end
lam = best; V = bv;
end
