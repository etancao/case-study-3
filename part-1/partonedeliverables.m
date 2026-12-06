% part B.3, deliverables for part 1 of case study
%make bench and clinical scanner
[Pb, Qb, Db] = makegeo(16,12); %bench scanner values
[Pc, Qc, Dc] = makegeo(64,32); %clinical scanner values

%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%% (a) clinical - sharp w = 0.75, 4 sensitivity maps + coverage map
pcs = 64;
Acs = make_forward(Pc, Qc, Dc, 0.75); %construct scanner
%set entries of clinical scanner below 10^-6 to 0, store as sparse (B.1)
Acs(Acs < 1e-6) = 0;
Acs = sparse(Acs);

%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%creating 4 rays
Uc = Dc - Qc; %measurement direction
LENc = sqrt(sum(Uc.^2,2)); %lengths of rays
[~, ii_short] = min(LENc); %shortest ray
[~, ii_long] = max(LENc); %longest ray
verts = find(Uc(:,1) ==0); %on the same x value
[~, vidx] = min(abs(Qc(verts,1)-0.5)); %closest to middle
ii_vert = verts(vidx); %index on verts
horz = find(Uc(:,2) ==0); %on same y value
[~, hidx] = min(abs(Qc(horz,2)-0.5)); %same as above but for horizontal rays
ii_horz = horz(hidx);

rays = [ii_short ii_long ii_vert ii_horz]; %4 rays
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

%imaging
image_namesc = {'Clinical Scanner - Sharp Corner (w = 0.75)', 'Clinical Scanner - Sharp Diagonal (w = 0.75)', 'Clinical Scanner - Sharp Vertical (Center) (w = 0.75)', 'Clinical Scanner - Sharp Horizontal (Center) (w = 0.75)'};
image_namesb = {'Clinical Scanner - Blurry Corner (w = 3)', 'Clinical Scanner - Blurry Diagonal (w = 3)', 'Clinical Scanner - Blurry Vertical (Center) (w = 3)', 'Clinical Scanner - Blurry Horizontal (Center) (w = 3)'};

%need to use full to sparse -> regular matrix (Acs)
%figure;
for r = 1:4 %loop for 4 sensitivity maps
    figure; 
%    subplot(2,3,r);
    imagesc(reshape(full(Acs(rays(r),:)),pcs, pcs));  %where each ray is row a_j
    axis image;
    colorbar;
    title(image_namesc{r});
end
%coverage map
figure; 
%subplot(2,3,5);
imagesc(reshape(full(sum(Acs,1)),pcs,pcs)); %sum function gives value of inner product of Acs & 1 vector
axis image;
colorbar;
title("Clinical Scanner - Sharp Coverage Map (A'*1)");
%sgtitle('Clinical Scanner, Sharp With w = 0.75');

%% (b) clinical - blurry w = 3, 4 sensitivity maps + coverage map
pcb = 64;
Acb = make_forward(Pc, Qc, Dc, 3);
Acb(Acb < 1e-6) = 0;
Acb = sparse(Acb);

%reuse same rays as above
figure;
for r=1:4
    %subplot(2,3,r);
    figure;
    imagesc(reshape(full(Acb(rays(r),:)),pcb, pcb));  %where each ray is row a_j
    axis image;
    colorbar;
    title(image_namesb{r});
end
%coverage map
%subplot(2,3,5);
figure; 
imagesc(reshape(full(sum(Acb,1)),pcb,pcb)); %sum function gives value of inner product of Acs & 1 vector
axis image;
colorbar;
title("Clinical Scanner - Blurry Coverage Map (A'*1)");
%sgtitle('Clinical Scanner, Blurry With w = 3');

%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%bench - plot of Ae_j for a center & corner pixel, mean cosine of cos(theta_{i,k}) over all pairs i~=k 

%choosing pixels
pixel_corner = 1 + (1-1) * 16;
pixel_mid = 8 + (8-1) * 16;
%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%% (c) sharp w = 0.8
pbs = 16;
Abs = make_forward(Pb, Qb, Db, 0.8); %construct scanner for sharp bench A
%set entries of bench scanner below 10^-6 to 0, store as sparse (B.1)
Abs(Abs < 1e-6) = 0;
Abs = sparse(Abs);

ae_corner = Abs(:, pixel_corner);
ae_mid = Abs(:, pixel_mid);

y_max = max([ae_corner; ae_mid]);

%plotting sharp bench A for corner and middle pixels

figure;
subplot(2, 1, 1);
plot(ae_corner, 'LineWidth', 1.2);
ylim([0, y_max * 1.05]);
xlabel('Measurement index i');
ylabel('(A e_j)_i');
title('Bench Sharp (w = 0.8): Corner Pixel');

subplot(2, 1, 2);
plot(ae_mid, 'LineWidth', 1.2);
ylim([0, y_max * 1.05]);
xlabel('Measurement index i');
ylabel('(A e_j)_i');
title('Bench Sharp (w = 0.8): Middle Pixel');

%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%mean cosine of cos(theta_{i,k}) over all pairs i~=k for sharp bench
Gs = Abs * Abs';
ns = sqrt(diag(Gs));
Cs = Gs ./ (ns*ns');

offdiagmask_s = ~eye(size(Cs,1), 'logical');
mean_cos_s = full(mean((Cs(offdiagmask_s)));

fprintf('Bench sharp (w = 0.8) mean off-diagonal cos(theta_{i,k}): %.4f\n', mean_cos_s);

%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%%
%% (d) bench (reference above)blurry w = 2
pbb = 16;
Abb = make_forward(Pb, Qb, Db, 2); %construct scanner for blurry bench A
%set entries of bench scanner below 10^-6 to 0, store as sparse (B.1)
Abb(Abb < 1e-6) = 0;
Abb = sparse(Abb);

ae_corner = Abb(:, pixel_corner);
ae_mid = Abb(:, pixel_mid);

y_max = max([ae_corner; ae_mid]);

%plotting blurry bench A for corner and middle pixels

figure;
subplot(2, 1, 1);
plot(ae_corner, 'LineWidth', 1.2);
ylim([0, y_max * 1.05]);
xlabel('Measurement index i');
ylabel('(A e_j)_i');
title('Bench Blurry (w = 2): Corner Pixel');

subplot(2, 1, 2);
plot(ae_mid, 'LineWidth', 1.2);
ylim([0, y_max * 1.05]);
xlabel('Measurement index i');
ylabel('(A e_j)_i');
title('Bench Blurry (w = 2): Middle Pixel');

%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
%mean cosine of cos(theta_{i,k}) over all pairs i~=k for blurry bench
Gb = Abb * Abb';
nb = sqrt(diag(Gb));
Cb = Gb ./ (nb*nb');

offdiagmask_b = ~eye(size(Cb,1), 'logical');
mean_cos_b = full(mean(Cb(offdiagmask_b)));

fprintf('Bench blurry (w = 2) mean off-diagonal cos(theta_{i,k}): %.4f\n', mean_cos_b);

%~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

%% (e) show phantom x0 @p = 16, p=64
%for p = 16;
X16 = make_phantom(16, 'shepp');
%for p = 64
X64 = make_phantom(64, 'shepp');

%show phantoms
figure;
subplot(1,2,1);
imagesc(X16);
axis image;
colormap gray;
colorbar;
title('shepp-logan, p=16');
subplot(1,2,2);
imagesc(X64);
axis image;
colormap gray;
colorbar;
title('shepp-logan, p=64');
sgtitle('Shepp-Logan phantoms');
