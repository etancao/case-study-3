clc;

resultsRand = zeros(1,20); %scores for random selection
resultsLarge = zeros(1,20); %scores for largest row size
resultsSpaced = zeros(1,20); %scores for exclusively evenly spaced indices

m = 150; 
lam = 0.1; %*

recRand = []; %*
recLarge = []; %*
recSpaced = []; %*

for(i = 1:20)
    seed = rand  * 100;
    ARand = make_scanner(seed);

    SRand = random_function(ARand.A,m);
    SRand = round(SRand);

    resultsRand(i) = score_design(ARand,SRand);

    AK = ARand.A(SRand, :); %*
    G = full(AK' * AK);
    Z = (G + lam * eye(size(G, 1))) \ G;
    recRand(:, i) = diag(Z);
end


for(j = 1:20)
    seed = rand * 100;
    ALarge = make_scanner(seed);
    
    SLarge = large_function(ALarge.A,m);
    SLarge = round(SLarge);

    resultsLarge(j) = score_design(ALarge,SLarge);

    AK = ALarge.A(SLarge, :); %*
    G = full(AK' * AK);
    Z = (G + lam * eye(size(G, 1))) \ G;
    recLarge(:, i) = diag(Z);
end

for(k = 1:20)
    seed = rand * 100;
    ASpaced = make_scanner(seed);
    SSpaced = spaced_function(ASpaced.A,m);
    SSpaced = round(SSpaced)';

    resultsSpaced(k) = score_design(ASpaced,SSpaced);

    AK = ASpaced.A(SSpaced, :);%*
    G = full(AK' * AK);
    Z = (G + lam * eye(size(G, 1))) \ G;
    recSpaced(:, i) = diag(Z);
end

meanRand = mean(resultsRand);
meanLarge = mean(resultsLarge);
meanSpaced = mean(resultsSpaced);

%Visualization:
figure;
hold on;

h1 = scatter(ones(size(resultsRand)), resultsRand, 36, 'o');
h2 = scatter(2 * ones(size(resultsLarge)), resultsLarge, 36, 'o');
h3 = scatter(3 * ones(size(resultsSpaced)), resultsSpaced, 36, 'o');

meanX = [1 2 3];
meanY = [meanRand meanLarge meanSpaced];
h4 = scatter(meanX, meanY, 120, 'k', '_');

xticks([1 2 3]);
xticklabels({'Random', 'Large', 'Spaced'});
xlim([0.5 3.5]);

ylabel('Score');
title('Reconstruction Error Points');
grid on;
hold off;

legend([h1 h2 h3 h4], {'Random', 'Large', 'Spaced', 'Mean'}, 'Location', 'best');
hold off;

fprintf("Mean of Random Selection: " + meanRand)
disp(' ')
fprintf("Mean of Largest Selection: " + meanLarge)
disp(' ')
fprintf("Mean of Spaced Selection: " + meanSpaced)
disp(' ')

%Recoverability Maps: %*
%recMapRand = mean(recRand, 2);
%recMapLarge = mean(recLarge, 2);
%recMapSpaced = mean(recSpaced, 2);
recMapRand = recRand(:,20);
recMapLarge = recLarge(:,20);
recMapSpaced = recSpaced(:,20);

n = numel(recMapRand);
p = round(sqrt(n));

figure;
tiledlayout(1, 3);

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

sgtitle('Recoverability maps, \lambda = 0.1');


%Recoverability Maps:
%{
% Recoverability maps
lam = 1;
n = size(ARand.A, 2);
p = round(sqrt(n));

recRand = zeros(n, 20);
recLarge = zeros(n, 20);
recSpaced = zeros(n, 20);

for i = 1:20
    seed = rand * 100;
    A = make_scanner(seed).A;

    K = round(random_function(A, m));
    AK = A(K, :);
    G = full(AK' * AK);
    Z = (G + lam * eye(n)) \ G;
    recRand(:, i) = diag(Z);
end

for i = 1:20
    seed = rand * 100;
    A = make_scanner(seed).A;

    K = round(large_function(A, m));
    AK = A(K, :);
    G = full(AK' * AK);
    Z = (G + lam * eye(n)) \ G;
    recLarge(:, i) = diag(Z);
end

for i = 1:20
    seed = rand * 100;
    A = make_scanner(seed).A;

    K = round(spaced_function(A, m));
    AK = A(K, :);
    G = full(AK' * AK);
    Z = (G + lam * eye(n)) \ G;
    recSpaced(:, i) = diag(Z);
end

recMapRand = mean(recRand, 2);
recMapLarge = mean(recLarge, 2);
recMapSpaced = mean(recSpaced, 2);

figure;
tiledlayout(1,3);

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

%}


% External Resources Used:
% Debugging assistance by WashU's version of Google's Gemini.