function xh = reg_recon(A, y, lambda)
%xh = argmin||Ax-y||^2 + lambda||x||^2 (minimize x)
[m, n] = size(A);
%solve the smaller system
if n <= m %A is tall/sq, so nxn system -> 
    xh = (A'*A +(lambda * speye(n)))\(A' * y);
else %A is wide, so mxm system -> 
    xh = A'*((A*A'+(lambda * speye(m)))\y);
end 
end
