% part B.3, deliverables for part 1 of case study
%make bench and clinical scanner
[Pb, Qb, Db] = makegeo(16,12); %bench scanner values
[Pc, Qc, Dc] = makegeo(64,32); %clinical scanner values

% (a) clinical - sharp w = 0.75, 4 sensitivity maps + coverage map
pcs = 64;
Acs = make_forward(Pc, Qc, Dc, 0.75); %construct scanner
%set entries of clinical scanner below 10^-6 to 0, store as sparse (B.1)
Acs(Acs < 1e-6) = 0;
Acs = sparse(Acs);

%choose 4 rays
Uc = Dc - Qc; %measurement direction
LENc = sqrt(sum(U.^2),2); %lengths of rays
[~, ii_short] = min(LENc); %shortest ray
[~, ii_long] = max(LENc); %longest ray
[]

rays = [ii_short ii_long ii_vert ii_horiz]; %4 rays

% (b) clinical - blurry w = 3, 4 sensitivity maps + coverage map

%bench - plot of Ae_j for a center & corner pixel, mean cosine of cos(theta_{i,k}) over all pairs i~=k 
% (c) sharp w = 0.8


% (d) bench (reference above)blurry w = 2


% (e) show phantom x0 @p = 16, p=64

