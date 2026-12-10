clc;

resultsRand = zeros(1,20); %scores for random selection
resultsLarge = zeros(1,20); %scores for largest row size
resultsSpaced = zeros(1,20); %scores for exclusively evenly spaced indices

m = 150; 

%{
for(i = 1:20)
    seed = rand;
    ARand = make_scanner(seed);

    SRand = random_function(ARand.A,m);
    SRand = round(SRand);

    resultsRand(i) = score_design(ARand,SRand);
end
%}

for(i = 1:20)
    seed = rand;
    ALarge = make_scanner(seed);
    
    SLarge = large_function(ALarge.A,m);
    SLarge = round(SLarge);

    resultsLarge(i) = score_design(ALarge,SLarge);
end

for(i = 1:20)
    seed = rand;
    ASpaced = make_scanner(seed);
    SSpaced = large_function(ASpaced.A,m);
    SSpaced = round(SSpaced);

    

end
