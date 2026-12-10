function S = choose_measurements(A, m)

sizeA = size(A);
M = sizeA(1);
n = sizeA(2);

arg = zeros(M,1);
oneVec = ones(n,1);
AOne = A*oneVec;

[process, indices] = sort(AOne, 'descend');


indicesToChoose = round(linspace(1,M,m));


S = zeros(m,1);


for(i = 1 : m)
    S(i) = indices(indicesToChoose(i));
end

end