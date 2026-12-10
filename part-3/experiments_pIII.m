%% SETUP
%clinical scanner
p = 64; q = 32; n = p^2;

[Pc, Qc, Dc]= makegeo(p,q);
X0c = make_phantom(p, 'shepp');
x0c = X0c(:);
Acs = make_forward(Pc, Qc, Dc, 0.75);
Acs(Acs < 1e-6) = 0; Acs = sparse(Acs);
lam_best = 10;

%% (E5) Finding it (clinical)
%show x1, reconstruction xh of y1 = Ax1+v @best lambda from E3, + anomaly's
%image Rr. Tabulate CR, sigma_bg, and CNR for lambdas [0.1, 1, 10, 100,
%1000]
p = 64; nu = 0.01;
%choose center somewhere in brain region, normalize. choose (45,45)
cen = [(45-0.5)/p, 1-(45-0.5)/p]; %normalize pixel center
X1c = add_anomaly(X0c, cen, 3, 0.1);
x1c = X1c(:);
delta = x1c - x0c; %anomaly

%background region, typical noise away from anomaly, choose (48, 22)
cenbg = [(22-0.5)/p, 1-(48-0.5)/p];
bgmask = add_anomaly(zeros(p), cenbg, 5, 1) > 0;


%reconstruct @best lambda;
[y1, ~] = measure(Acs, x1c, nu);
xh1 = reg_recon(Acs, y1, lam_best);
Rdelta = reg_recon(Acs, Acs*delta, lam_best);

figure('position', [100 100 1200 400]);
subplot(1,3,1);
imagesc(X1c);
axis image; colorbar; hold on;
contour(bgmask, [0.5,0.5], 'r'); %red outline for background image
title('x_1 = x_0 + \delta');
subplot(1,3,2);
imagesc(reshape(xh1, p,p)); %reconstruction of x_hat at lambda = 10
axis image; colorbar;
title('reconstruction @best lambda=10');
subplot(1,3,3);
imagesc(reshape(Rdelta,p,p)); %reconstruction of anomaly
axis image; colorbar;
title('anomaly image R\delta');
colormap gray;
sgtitle('(E5) clinical, sharp, anomaly r = 3pixels, a = 0.1, \nu = 0.01');

%tabulate data
lamsE5 = [0.1,1,10,100,1000];
CR5 = zeros(1,5);
sig5 = zeros(1,5);
CNR5 = zeros(1,5);

for a = 1:5
    [CR5(a), sig5(a), CNR5(a)]=detectability(Acs, lamsE5(a), delta, nu, bgmask);
end
fprintf('\n(E5) lambda      CR      sigma_bg        CNR\n');
for a=1:5
    fprintf('       %-8g    %.3f    %.4f        %.2f\n', lamsE5(a), CR5(a), sig5(a), CNR5(a));
end


% [new part - cut, pull, paste, then push]_________________________________________________________________________________________________
%% D.2 - Missing Measurements
%Setup: selector_k is created based on the made measurements
[Pcm, Qcm, Dcm, side, pairs]= makegeo(p,q);
sizeClinical = (size(Acs)); %size of the clinical matrix
m = sizeClinical(1); %# of measurements [verify]
eK = eye(m); %collection of ek for each k

%(E8) M1: Random Dropout (a fraction f of measurements is randomly chosen to be
%lost)
% Prediction: When Ak goes from tall to wide, there will be a very sharp
% change in error due to the severe lack of measurements.

fs = [0 0.25 0.5 0.75 0.9]; %Given proportions of f
isSame = true; %checks if random selection chose the same row
indToRemove = zeros(m, 1); %used to check if the index was checked [1]


plotSize = zeros(1,5); %Store sizes |K|
plotError = zeros(15,1); %Store errors

plotErrorInd = 1;

for currf = 1:5 %Drawing for each f:
    numberMiss = fs(currf) * m; %number of measurements to ignore
    plotx(currf) = numberMiss;
    for currDraw = 1:3 %Add to plot for each draw
        S = zeros(1, m);%Establishing S
        %disp(S)
        disp(currDraw)
        disp(numberMiss)
        for i = 1 : numberMiss %collect indexes of measurements to not use
            disp('test')
            while isSame == true %checks if random selection chose the same row
                toRemove = floor(rand * m); 
                disp(toRemove)
                if(indToRemove(toRemove) == 0)
                    indToRemove(toRemove) = 1;
                    isSame = false;
                end
                % Once while loop is done,
            end
            %disp(i)
        end %indexes collected. Form new matrix S from indices
        for i = 1 : m 
            if(indToRemove(i) == 0)
                S = [S; eK(i,:)];
            end
        end
        %finding error from S:
        s(1,:) = [];
        Ak = S * Acs
        yk = Ak * x0c; %y = A*x0 (exact data)
        Akps = (Ak'*Ak)\Ak'; %construct pseudoinverse of Ak
        xhk = Akps * yk; %reconstruct xk2 hat
        Rk = Akps * Ak; %resolution matrix, pinv(Ak2)*Ak2
        rel_errk = norm(xhk-x0c)/norm(x0c); %relative error
        plotError(plotErrorInd * currDraw) = rel_errk;
    end
end

figure;
plot()


%% M2 (E7): Blocked side (every measurement using a detector on the top side is lost)
sizeS2 = 0; %keeps the size of eventual size of matrix S2

S2 = zeros(1,m); %initializing S2[verify if this works]
for i = 1:m
    if(side(pairs(1,i)) && side(pairs(i,1)) ~= 1) %check if either of the pair is on top[error]
        S2 = [S2; eK(i,:)];
        sizeS2 = sizeS2 + 1;
        %disp(sizeS2)
    end
end

Ak2 = S2 * Acs; %Computing Ak (Acs with only k working measurements)

%[get help with the top section. For now:]
%Finding relative error:
yk2 = Ak2 * x0c; %y = A*x0 (exact data)
Ak2ps = (Ak2'*Ak2)\Ak2'; %construct pseudoinverse of Ak
xhk2 = Ak2ps * yk2; %reconstruct xk2 hat
Rk2 = Ak2ps * Ak2; %resolution matrix, pinv(Ak2)*Ak2
rel_errk2 = norm(xhk2-x0c)/norm(x0c); %relative error

% Recoverability map:
recoverK2 = diag(Rk2);

% Visualization:
figure;
imagesc(recoverK2);
axis image;
colorbar;
title("Recoverability Map (No Top-Side Detectors)");

fprintf("(M2) |K|: " + sizeS2)
fprintf("(M2) relative error: " + rel_errk2)



% M3 (E7): One-sided access:

sizeS3 = 0; %keeps the size of eventual size of matrix S2
S3 = zeros(1,m); %initializing S2[verify if this works]

for(i = 1:m)
   %Same as S2, but check exclusively if both are on bottom, left[do]
end

Ak3 = S3 * Acs; %Computing Ak (Acs with only k working measurements)

%Finding relative error:
yk3 = Ak3 * x0c; %y = A*x0 (exact data)
Ak3ps = (Ak3'*Ak3)\Ak3'; %construct pseudoinverse of Ak
xhk3 = Ak3ps * yk3; %reconstruct xk2 hat
Rk3 = Ak3ps * Ak3; %resolution matrix, pinv(Ak2)*Ak2
rel_errk3 = norm(xhk3-x0c)/norm(x0c); %relative error

% Recoverability map:
recoverK2 = diag(Rk3);

