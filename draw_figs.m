% draw_figs.m
% Generates the three figures of the paper as EPS, under the file names the
% manuscript expects (write them next to the .tex file):
%   fig1_spectrum.eps : Figure 5.1. Sorted spectrum of the moment operator
%                    A on Sym^5 at (n,d) = (3,5), drawn from the closed form
%                    (no eig call): three layers mu_0 < mu_1 < mu_2 with
%                    multiplicities 11, 7, 3, the dimensions of H_5, H_3, H_1
%                    (Proposition 3.6).
%   fig2_bounds.eps : Figure 5.2. Average lower bound
%                    c_{n,d} = (d!)^2 n^2 / prod(n+2i)^2 against the ambient
%                    uniform bound n^{-(2d-1)}, for d = 2,3,4,5 and n = 2..30.
%                    Supports Corollary 3.10: the average bound dominates, and
%                    the improvement factor c_{n,d} n^{2d-1} grows linearly
%                    towards (d!)^2 n.
%   fig3_loglog.eps : Figure 5.3. Log-log gain curves of the rigidity probes of
%                    flat gudeco tensors for the three non-flat patterns of
%                    Table 5.3 (slope 1 for the rigid all-positive pattern,
%                    slope 1.91 for the mixed one at (2,2)).
% The three blocks are independent; only the second one draws random numbers
% (seed 20261107, reset at the start of the block), so the output is
% reproducible and does not depend on the order of the blocks.
% Output: fig1_spectrum.eps, fig2_bounds.eps, fig3_loglog.eps (in the
% current folder; run this script in the folder holding the .tex file).
clear; clc;

%% ---------------- Figure 5.2 : average vs uniform bound ----------------
nv = 2:30;
ds = [2 3 4 5];
lstyle = {'r-o','g-s','b-^','m-d'};
figure('Color','w','Position',[80 80 700 440]);
hold on;
for k = 1:numel(ds)
    d = ds(k);
    cv = zeros(size(nv)); uv = zeros(size(nv));
    for i = 1:numel(nv)
        n = nv(i);
        cv(i) = (factorial(d)^2 * n^2) / prod(n + 2*(0:d-1))^2;
        uv(i) = n^(-(2*d-1));
    end
    loglog(nv, cv, lstyle{k}, 'LineWidth',1.7, 'MarkerSize',5, ...
        'DisplayName', sprintf('average $c_{n,%d}$', d));
    loglog(nv, uv, [lstyle{k}(1) '--'], 'LineWidth',1.1, ...
        'DisplayName', sprintf('uniform $n^{-(2\\cdot %d-1)}$', d));
end
xlabel('$n$','FontSize',11,'Interpreter','latex');
ylabel('fraction of $\|T\|_F^2$','FontSize',11,'Interpreter','latex');
title('Average bound $c_{n,d}$ versus uniform bound $n^{-(2d-1)}$','FontSize',10);
legend('Location','NorthEast','FontSize',8,'Interpreter','latex');
set(gca,'FontSize',10);
grid on;
print(gcf,'-depsc2','fig2_bounds');
fprintf('fig2_bounds.eps written\n');

%% ---------------- Figure 5.3 : log-log rigidity probes ----------------
rng(20261107);
ts = [0.003 0.01 0.03 0.1 0.3];
sel = {2,2,1; 2,2,3; 3,2,2};      % (n,d,pattern)
colr = {'r-o','g-s','b-^'};
lbl  = {'(2,2) all-positive','(2,2) mixed','(3,2) checkerboard'};
figure('Color','w','Position',[120 80 700 420]);
hold on;
for ci = 1:size(sel,1)
    n = sel{ci,1}; d = sel{ci,2}; pk = sel{ci,3};
    [U,~] = qr(randn(n)); [V,~] = qr(randn(n));
    if pk == 1, S = ones(n); elseif pk == 2, S = checker(n); else, S = [1 1; 1 -1]; end
    G = buildflat(U,V,S,d,n); c = 1/n;
    P = psbasemat(d,n); B = spanmat(U,V,d,n);
    Hw = null((P'*B)');
    ew = Hw*randn(size(Hw,2),1); ew = ew/norm(ew);
    E0 = reshape(P*ew, repmat(n,1,2*d));
    gv = zeros(1,numel(ts));
    for ti = 1:numel(ts)
        lam = hopmgen(G + ts(ti)*E0, 2*d, n, 100, 500, 1e-12, U, V);
        gv(ti) = abs(lam)/c - 1;
    end
    loglog(ts, gv, colr{ci}, 'LineWidth',1.8, 'MarkerSize',7, 'DisplayName', lbl{ci});
    fprintf('fig3_loglog (%d,%d,pat%d) gains %s\n', n,d,pk, sprintf('%.2e ',gv));
end
loglog(ts, ts, 'k--', 'LineWidth',1.2, 'DisplayName','reference slope 1');
loglog(ts, ts.^1.91, 'k:','LineWidth',1.2,'DisplayName','reference slope 1.91');
xlabel('$t$','FontSize',11,'Interpreter','latex');
ylabel('gain $n\|G+t\mathcal{E}\|_\sigma - 1$','FontSize',11,'Interpreter','latex');
title('Log-log gains of hiding-direction probes (flat vs rigid)','FontSize',10);
legend('Location','NorthWest','FontSize',9,'Interpreter','latex');
set(gca,'FontSize',10);
grid on;
print(gcf,'-depsc2','fig3_loglog');
fprintf('fig3_loglog.eps written\n');

%% ---------------- Figure 5.1 : spectrum staircase of the moment operator ----
% Closed-form spectrum of A on Sym^d at (n,d) = (3,5): the three harmonic
% layers mu_0 < mu_1 < mu_2 with multiplicities dim H_5, dim H_3, dim H_1.
n = 3; d = 5;
lamd = factorial(d)/prod(n + 2*(0:d-1));
nlay = floor(d/2)+1;
muj = zeros(1,nlay);
ev = []; gr = [];
for j = 0:floor(d/2)
    muj(j+1) = lamd;
    for i = 0:j-1
        muj(j+1) = muj(j+1)*(n + 2*(d-1-i))/(2*(i+1));
    end
    b1 = d-2*j; b2 = d-2*j-2;
    if b2 < 0
        hj = nchoosek(n+d-2*j-1, b1);
    else
        hj = nchoosek(n+d-2*j-1, b1) - nchoosek(n+d-2*j-3, b2);
    end
    ev = [ev, repmat(muj(j+1),1,hj)]; %#ok<AGROW>
    gr = [gr, repmat(j,1,hj)]; %#ok<AGROW>
end
[evs, ord] = sort(ev); grs = gr(ord);
x = 1:numel(evs);
figure('Color','w','Position',[140 80 700 420]);
hold on;
plot(x, evs, 'k-', 'LineWidth', 1.1);
cols = {'r','g','b'};
% horizontal reference lines at the layer values
for g = 0:nlay-1
    plot([0, numel(evs)+1], [muj(g+1) muj(g+1)], [cols{g+1} '--'], ...
        'LineWidth', 1.0);
end
xlabel('eigenvalue index','FontSize',11);
ylabel('eigenvalue','FontSize',11);
title('Sorted spectrum of the moment operator $A|_{\mathrm{Sym}^5}$ at $(n,d)=(3,5)$', ...
    'FontSize',10,'Interpreter','latex');
% scatter series with explicit handles for the legend
hsc = gobjects(1,nlay);
lgnd = cell(1,nlay);
for g = 0:nlay-1
    xs = x(grs==g); ys = evs(grs==g);
    hsc(g+1) = plot(xs, ys, [cols{g+1} 'o'], 'MarkerSize', 6.5, ...
        'MarkerFaceColor', cols{g+1}, 'LineStyle','none');
    lgnd{g+1} = sprintf('$\\mu_{%d}\\;(\\mathrm{mult.}\\;%d)$', g, numel(xs));
end
legend(hsc, lgnd, 'Location','NorthWest','FontSize',9,'Interpreter','latex');
set(gca,'FontSize',10);
grid on;
print(gcf,'-depsc2','fig1_spectrum');
fprintf('fig1_spectrum.eps written: layers mu = %s, multiplicities %s\n', ...
    sprintf('%.7f ', muj), sprintf('%d ', histc(grs, 0:nlay-1)));

%% ---------------- local functions ----------------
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

function S = checker(n)
S = ones(n);
for i = 1:n
    for j = 1:n
        if mod(i+j,2) == 1, S(i,j) = -1; end
    end
end
end

function C = combsrep(n,d)
ck = nchoosek(1:n+d-1, d);
C = ck - (0:d-1);
end

function t = symtens(alpha, n, d)
t = zeros(repmat(n,1,d));
up = unique(perms(alpha),'rows');
for k = 1:size(up,1)
    lin = up(k,1);
    for q = 2:d, lin = (lin-1)*n + up(k,q); end
    t(lin) = t(lin) + 1;
end
end

function P = psbasemat(d,n)
% Orthonormal basis of the partially-symmetric subspace PS (n^d x n^d).
mis = combsrep(n,d); m = size(mis,1);
Bs = zeros(n^d, m);
for a = 1:m
    t = symtens(mis(a,:), n, d);
    Bs(:,a) = t(:)/norm(t(:));
end
N = n^(2*d);
P = zeros(N, m*m); kk = 0;
for a = 1:m
    for b = 1:m
        kk = kk+1; P(:,kk) = kron(Bs(:,b), Bs(:,a));
    end
end
end

function A = tangblock(u, kk, n, d)
A = zeros(repmat(n,1,d));
if d == 1
    A(kk) = 1; return
end
OT = combsall(n, d-1);
for s = 1:d
    for r = 1:size(OT,1)
        tup = zeros(1,d); c = 1;
        for q = 1:d
            if q == s, tup(q) = kk; else, tup(q) = OT(r,c); c = c+1; end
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
        OT(r+1,c) = mod(v,n)+1; v = floor(v/n);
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
            TT = [TT, e(:)];
            Ay = tangblock(V(:,j), k, n, d);
            f = reshape(kron(Ay(:), ui(:)), repmat(n,1,2*d));
            TT = [TT, f(:)];
        end
    end
end
B = [W, TT];
end

function W = gridmat(U,V,d,n)
N = n^(2*d); W = zeros(N, n*n); kk = 0;
for i = 1:n
    for j = 1:n
        kk = kk+1; om = psrankone(U(:,i),V(:,j),d,n);
        W(:,kk) = om(:);
    end
end
end

function [lam, V] = hopmgen(T, D, n, nstart, maxit, tol, grdU, grdV)
% Multi-start AHOP with grid-point initial values (as in rigidity_probe.m).
best = NaN; bv = [];
nn = n*n;
for s = 1:nstart + nn
    V = cell(D,1);
    if s <= nn
        i = ceil(s/n); j = mod(s-1,n)+1;
        dd = D/2;
        for k = 1:dd, V{k} = grdU(:,i)/norm(grdU(:,i)); end
        for k = dd+1:D, V{k} = grdV(:,j)/norm(grdV(:,j)); end
    else
        for k = 1:D
            v = randn(n,1); V{k} = v/norm(v);
        end
    end
    lamold = 0;
    for it = 1:maxit
        for k = 1:D
            rest = setdiff(1:D, k);
            Ts = reshape(permute(T,[k,rest]), [n, n^(D-1)]);
            kv = 1;
            for q = D-1:-1:1
                kv = kron(kv, V{rest(q)});
            end
            g = Ts*kv; ng = norm(g);
            if ng < 1e-14, break; end
            V{k} = g/ng;
        end
        lam = 1;
        for k = D:-1:1
            lam = kron(lam, V{k});
        end
        lam = lam'*T(:);
        if abs(lam - lamold) <= tol*max(1,abs(lamold))
            lamold = lam; break;
        end
        lamold = lam;
    end
    if isnan(best) || abs(lamold) > abs(best)
        best = lamold; bv = V;
    end
end
lam = best; V = bv;
end