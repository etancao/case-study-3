function xh = reg_recon(A, y, lambda)
%xh = argmin||Ax-y||^2 + lambda||x||^2 (minimize x)
%both forms are equal -> 
[m, n] = size(A);
%solve the smaller system
if n <= m %A is tall/sq, so nxn system -> solve (A'A+(lambda*I))^-1A'y = xh
    xh = (A'*A +(lambda * speye(n)))\(A' * y);
else %A is wide, so mxm system -> solve A'(AA'+(lambda*I))^-1y
     %let (AA'+lambda*I)z = y, then xh = A'z (intermediate value)
    xh = A'*((A*A'+(lambda * speye(m)))\y);
   
end 
end
