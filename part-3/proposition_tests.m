clc;

resultsRand = zeros(1,20); %scores for random selection
resultsLarge = zeros(1,20); %scores for largest row size
resultsSpaced = zeros(1,20); %scores for exclusively evenly spaced indices

m = 150; 

testCol = make_scanner(0.23);
test = testCol.A;
m = 150;

for(i = 1:20)
    seed = rand;
    testRand = make_scanner(seed);
    ARand = testRand.A;

end

for(i = 1:20)
    testLarge = make_scanner(seed);
    ALarge = testLarge.A;
end

for(i = 1:20)
    testSpaced = make_scanner(seed);
    ASpaced = testSpaced.A;
end
