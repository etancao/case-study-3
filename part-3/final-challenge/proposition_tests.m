clc;

resultsRand = zeros(1,20); %scores for random selection
resultsLarge = zeros(1,20); %scores for largest row size
resultsSpaced = zeros(1,20); %scores for exclusively evenly spaced indices

m = 150; 


for(i = 1:20)
    seed = rand  * 100;
    ARand = make_scanner(seed);

    SRand = random_function(ARand.A,m);
    SRand = round(SRand);

    resultsRand(i) = score_design(ARand,SRand);
end


for(j = 1:20)
    seed = rand * 100;
    ALarge = make_scanner(seed);
    
    SLarge = large_function(ALarge.A,m);
    SLarge = round(SLarge);

    resultsLarge(j) = score_design(ALarge,SLarge);
end

for(k = 1:20)
    seed = rand * 100;
    ASpaced = make_scanner(seed);
    SSpaced = spaced_function(ASpaced.A,m);
    SSpaced = round(SSpaced)';

    resultsSpaced(k) = score_design(ASpaced,SSpaced);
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

%{
figure;
x_groups = [1,2,3];

n_per_group = m;

x = repelem(x_groups, n_per_group);
y = [resultsRand, resultsLarge, resultsSpaced];

scatter(x, y, 'filled')
xticks(x_groups)
%}

%{
figure;

Y = [resultsRand(:), resultsLarge(:), resultsSpaced(:)];
b = bar(Y, 'grouped');
hold on;

for s = 1:size(Y, 2)
    scatter(b(s).XEndPoints, Y(:, s), 36, b(s).FaceColor, 'filled', ...
        'MarkerEdgeColor', 'k');
end

xlabel('Test Index');
ylabel('Score');
legend({'Random', 'Large', 'Spaced'}, 'Location', 'best');
title('Comparative Results');
grid on;
%}

% External Resources Used:
% Debugging assistance by WashU's version of Google's Gemini.