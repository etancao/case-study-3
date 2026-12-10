clc;

resultsRand = zeros(1,20); %scores for random selection
resultsLarge = zeros(1,20); %scores for largest row size
resultsSpaced = zeros(1,20); %scores for exclusively evenly spaced indices
resultsChoose = zeros(1,20); %scores for our function

m = 150; %competition standard # of measurements
lam = 0.1; %*

recRand = []; %Sample recoverability maps
recLarge = [];
recSpaced = [];
recChoose = [];

for(i = 1:20)
    seed = rand  * 100;
    ARand = make_scanner(seed); %make random scanner

    SRand = random_function(ARand.A,m); %randomly select indices
    SRand = round(SRand);

    resultsRand(i) = score_design(ARand,SRand); %get score based on S,A, put into score vector

    % Getting the recoverability map for the current AK:
    AK = ARand.A(SRand, :); %*
    G = full(AK' * AK);
    Z = (G + lam * eye(size(G, 1))) \ G;
    recRand(:, i) = diag(Z);
end


for(j = 1:20)
    seed = rand * 100;
    ALarge = make_scanner(seed); %make random scanner
    
    SLarge = large_function(ALarge.A,m); %select highest-impact indices
    SLarge = round(SLarge);

    resultsLarge(j) = score_design(ALarge,SLarge); %get score based on S,A, put into score vector

    % Getting the recoverability map for the current AK:
    AK = ALarge.A(SLarge, :); %*
    G = full(AK' * AK);
    Z = (G + lam * eye(size(G, 1))) \ G;
    recLarge(:, i) = diag(Z);
end

for(k = 1:20)
    seed = rand * 100;
    ASpaced = make_scanner(seed); %make random scanner
    
    SSpaced = spaced_function(ASpaced.A,m); %select highest-impact indices
    SSpaced = round(SSpaced)';

    resultsSpaced(k) = score_design(ASpaced,SSpaced); %get score based on S,A, put into score vector

    % Getting the recoverability map for the current AK:
    AK = ASpaced.A(SSpaced, :);%*
    G = full(AK' * AK);
    Z = (G + lam * eye(size(G, 1))) \ G;
    recSpaced(:, i) = diag(Z);
end

for(l = 1:20)
    seed = rand  * 100;
    AChoose = make_scanner(seed); %make random scanner

    SChoose = choose_measurements(AChoose.A,m); %[finish function]
    SChoose = round(SChoose);

    resultsChoose(l) = score_design(AChoose,SChoose); %get score based on S,A, put into score vector

    % Getting the recoverability map for the current AK:
    AK = AChoose.A(SChoose, :); %*
    G = full(AK' * AK);
    Z = (G + lam * eye(size(G, 1))) \ G;
    recChoose(:, l) = diag(Z);
end

%Finding mean values of results:
meanRand = mean(resultsRand);
meanLarge = mean(resultsLarge);
meanSpaced = mean(resultsSpaced);
meanChoose = mean(resultsChoose);

%Visualization:
figure;
hold on;

h1 = scatter(ones(size(resultsRand)), resultsRand, 36, 'o');
h2 = scatter(2 * ones(size(resultsLarge)), resultsLarge, 36, 'o');
h3 = scatter(3 * ones(size(resultsSpaced)), resultsSpaced, 36, 'o');
h4 = scatter(4 * ones(size(resultsChoose)), resultsChoose, 36, 'o');

meanX = [1 2 3 4];
meanY = [meanRand meanLarge meanSpaced meanChoose];
h5 = scatter(meanX, meanY, 120, 'k', '_');

xticks([1 2 3 4]);
xticklabels({'Random', 'Large', 'Spaced', 'Choose Measurements'});
xlim([0.5 4.5]);

ylabel('Score');
title('Reconstruction Error Points');
grid on;
hold off;

legend([h1 h2 h3 h4 h5], {'Random', 'Large', 'Spaced', 'Choose Measurements' 'Mean'}, 'Location', 'best');
hold off;

fprintf("Mean of Random Selection: " + meanRand)
disp(' ')
fprintf("Mean of Largest Selection: " + meanLarge)
disp(' ')
fprintf("Mean of Spaced Selection: " + meanSpaced)
disp(' ')
fprintf("Mean of Choose Measurements Selection: " + meanChoose)
disp(' ')

%Recoverability Maps:
recMapRand = recRand(:,20); %Take the 20th map as a sample
recMapLarge = recLarge(:,20);
recMapSpaced = recSpaced(:,20);
recMapChoose = recChoose(:,20);

n = numel(recMapRand);
p = round(sqrt(n));

figure;
tiledlayout(1, 4);

nexttile;
imagesc(reshape(recMapRand, p, p));
axis image off;
colorbar;
title('Random');

nexttile;
imagesc(reshape(recMapLarge, p, p));
axis image off;
colorbar;
title('Large');

nexttile;
imagesc(reshape(recMapSpaced, p, p));
axis image off;
colorbar;
title('Spaced');

nexttile;
imagesc(reshape(recMapChoose, p, p));
axis image off;
colorbar;
title('Choose');

sgtitle('Recoverability maps, \lambda = 0.1');


% External Resources Used:
% Debugging assistance by WashU's version of Google's Gemini.