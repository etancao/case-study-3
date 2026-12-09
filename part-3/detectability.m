function [CR, sig, CNR] = dectability(A, lambda, delta, nu, bgmask)

[m,n] = size(A);
p = sqrt(n);

X0 = make_phantom(p,'shepp');
x1 = X0(:) + delta(:);
delta = delta(:);
bgmask = bgmask(:);
a = max(delta);

ndraw = 10;
V = zeros(m, ndraw);
for d = 1:ndraw;
    [~, V(:,d)] = measure(A, x1, nu);
end

Z = reg_recon(A, [A*delta, V], lambda);
Rd = Z(:,1);
Nv = Z(:, 2:end);

CR = max(Rd)/a;
bgv = Nv(bgmask, :);
sig = std(bgv(:));
CNR = a*CR / sig;

end


