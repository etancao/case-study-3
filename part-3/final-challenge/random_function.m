function S = random_function(A, m)

sizeA = size(A);
M = sizeA(1);
n = sizeA(2);

arg = zeros(M,1);
isSelected = true;

for(i = 1 : m)
    while(isSelected == true)
        ind = ceil(rand * M);
        if(arg(ind) == 0)
            arg(ind) = 1;
            isSelected = false;
        end
    end
    isSelected = true;
end

S = zeros(m,1);

index = 1;

for(j = 1 : M)
    if(arg(j)==1)
        S(index,1) = j;
        index = index + 1;
    end
end

end