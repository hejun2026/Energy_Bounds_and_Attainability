% nonrank1_probe.m
% Supplementary probes for the open case d=2, n>=3, nonconstant pattern
% that is NOT rank one (Remark 4.11): same protocol as Part A of
% rigidity_probe.m -- (n,d)=(3,2), dim H = 9, six random hiding directions,
% t in {0.003,0.01,0.03,0.1,0.3}, AHOPM with the grid points included
% (500 random starts, tol 1e-12).
% Patterns: S1 = [1 1 1; 1 -1 1; 1 1 -1], S2 = [1 1 1; 1 1 -1; 1 -1 1]
% (the two non-rank-one patterns of the review), and S3 = J - 2I
% (no constant row or column) as a robustness control; the all-positive
% pattern is rerun on the same (U,V) as the rank-one rigid reference.
% Output: results_nonrank1_probe.txt
clear; clc;
rng(20261107);
fid = fopen('results_nonrank1_probe.txt', 'w');
fprintf(fid, 'Non-rank-one pattern probes, d=2, n=3, rng seed 20261107\r\n');
fprintf(fid, 'G = G_S/n, ||G||_sigma = 1/n; gain = n*||G+tE||_sigma - 1\r\n');
fprintf(fid, 'six random hiding directions per pattern\r\n\r\n');

tB = [0.003 0.01 0.03 0.1 0.3];
ndir = 6;
n = 3; d = 2;

[U,~] = qr(randn(n)); [V,~] = qr(randn(n));
P = psbasemat(d,n);
B = spanmat(U,V,d,n);
Hw = null((P'*B)');
dimH = size(Hw,2);
fprintf(fid, '(n=%d,d=%d) dimPS=%d dimH=%d\r\n\r\n', n, d, size(P,2), dimH);
fprintf('dimH=%d\n', dimH);

pats = {ones(n), 'all-positive (reference)'; ...
        [1 1 1; 1 -1 1; 1 1 -1], 'S1'; ...
        [1 1 1; 1 1 -1; 1 -1 1], 'S2'; ...
        (ones(n) - 2*eye(n)), 'S3=J-2I'};
for pk = 1:size(pats,1)
    S = pats{pk,1}; lbl = pats{pk,2};
    rk = rank(S);
    G = buildflat(U,V,S,d,n); c = 1/n;
    fprintf(fid, 'pattern %s: rank(S)=%d\r\n', lbl, rk);
    fprintf('pattern %s: rank=%d\n', lbl, rk);
    maxg03 = 0; slopes = []; allg = [];
    for diri = 1:min(ndir,dimH)
        ew = Hw*randn(dimH,1); ew = ew/norm(ew);
        E0 = reshape(P*ew, repmat(n,1,2*d));
        gv = zeros(numel(tB),1);
        for ti = 1:numel(tB)
            lam = hopmgen(G + tB(ti)*E0, 2*d, n, 100, 500, 1e-12, U, V);
            gv(ti) = abs(lam)/c - 1;
        end
        allg = [allg, gv]; %#ok<AGROW>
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
        fprintf(fid, '  SUMMARY (%s): max gain at t=0.3 = %.2e ; flat\r\n\r\n', lbl, maxg03);
    else
        fprintf(fid, '  SUMMARY (%s): max gain at t=0.3 = %.2e ; mean slope %.2f ; mean gain at t=0.1 = %.2e\r\n\r\n', ...
            lbl, maxg03, mean(slopes), mean(allg(:,4)));
    end
end
fclose(fid);
disp('nonrank1_probe done');

% ------------------------- local functions (copied from rigidity_probe.m) --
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

function W = gridmat(U,V,d,n)
N = n^(2*d); W = zeros(N, n*n); k = 0;
for i = 1:n
    for j = 1:n
        k = k+1; om = psrankone(U(:,i),V(:,j),d,n);
        W(:,k) = om(:);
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

function [lam, V] = hopmgen(T, D, n, nstart, maxit, tol, grdU, grdV)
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
