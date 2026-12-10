function S = large_function(A, m)

sizeA = size(A);
M = sizeA(1);
n = sizeA(2);

arg = zeros(M,1);
oneVec = ones(n,1);
AOne = A*oneVec;

[process, indices] = sort(AOne, 'descend');

S = indices(1:m);

end