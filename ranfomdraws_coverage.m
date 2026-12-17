N = 1e6;
Nsub = 1e3;
s1 = randn([N,1]);
s2 = randn([N,1]);
isub = randperm(N,Nsub);
s1sub = s1(isub);
s2sub = s2(isub);

g1 = linspace(-4,4,50);
g2 = linspace(-4,4,51);
[C,~,mid,~] = histcn([s1,s2],g1,g2);
[Csub,~,mid,~] = histcn([s1sub,s2sub],g1,g2);

Csub(Csub==0) = NaN;
Crel = Csub./C;
Perr = sqrt(Csub)./C;

t = tiledlayout(3,2);

hca = nexttile;
pcolor(hca,mid{1},mid{2},C')
shading(hca,'flat')
hcb = colorbar(hca);

hca = nexttile;
pcolor(hca,mid{1},mid{2},Csub')
shading(hca,'flat')
hcb = colorbar(hca);

hca = nexttile;
pcolor(hca,mid{1},mid{2},(Crel)')
shading(hca,'flat')
hcb = colorbar(hca);
hca.CLim = [0 0.2];

hca = nexttile;
pcolor(hca,mid{1},mid{2},log10(Crel)')
shading(hca,'flat')
hcb = colorbar(hca);
%hca.CLim = [0 0.2];

hca = nexttile;
pcolor(hca,mid{1},mid{2},log10(Perr)')
shading(hca,'flat')
hcb = colorbar(hca);
