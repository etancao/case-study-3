function S = spaced_function(A, m)

sizeA = size(A);
M = sizeA(1);
n = sizeA(2);

S = round(linspace(1,M,m));

end