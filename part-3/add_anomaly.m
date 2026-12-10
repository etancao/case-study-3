function X1 = add_anomaly(X0, c, r, a)
%function add_anomaly, which returns x0 plus a disk equal to value of a.

p = size(X0, 1);

% get pixel centers
[Jg, Ig] = meshgrid(1:p,1:p);
xcen = (Jg - 0.5)/p; %center of x coordinates
ycen = 1 - (Ig - 0.5)/p; %center of y coordinate

distanc = p*sqrt((xcen-c(1)).^2 + (ycen-c(2)).^2); %distance bt pixel centers and c

inside = distanc<=r;
X1 = X0;
X1(inside) = X1(inside) + a; %add contrast onto disc

end
