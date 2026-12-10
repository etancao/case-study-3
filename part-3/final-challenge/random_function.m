function S = random_function(A, m)

arg = zeros(1,150);
isSelected = true;

for(i = 1 : m)
    while(isSelected == true)
        ind = ceil(rand * m);
        if(arg(ind) == 0)
            arg(ind) = 1;
            isSelected = false;
        end
    end
    isSelected = true;
end

sizeA = size(A);
M = sizeA(1);
n = sizeA(2);

S = zeros(1,n);

for(j = 1 : M)
    if(arg(j)==1)
        S = [S; A(j,:)]
    end
end

S(1,:) = [];

end