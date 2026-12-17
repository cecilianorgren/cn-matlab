% Save path
localuser = 'cecilianorgren';
pathSave = ['/Users/' localuser '/IRFU Dropbox/Cecilia Norgren/Data/GMM_v1/'];
%pathSave = ['/Users/' localuser '/IRFU Dropbox/Cecilia Norgren/Data/GMM_v2/'];
listFiles = dir([pathSave '*iFF*']);
nFiles = numel(listFiles);

thrBx = 5;
%%
tic
%stats = gmmCrossEventStatistics(listFiles(1:100),'stats',{'bicmin','bicchord','l1'},'thrL1',[0.05:0.05:0.2]);
%stats = gmmCrossEventStatistics(listFiles(1:2),'stats',{'bicmin','bicchord','l1','cold'},'thrL1',[0.05:0.05:0.2],'coldArgs',{'maxColdEV',500});
stats_bx5 = gmmCrossEventStatistics(listFiles(1:10),...
  'stats',{'bicmin','bicchord','l1'}, ...
  'thrL1',[0.05:0.05:0.2],'coldArgs',{}, ...
  'covariates',{'B','curvB'}, ...
  'vdfFilter',@(GM) GM.getTS('B').x.data < thrBx);
%%
stats_ = gmmCrossEventStatistics(listFiles(1:10),...
  'stats',{'bicmin','bicchord','l1'}, ...
  'thrL1',[0.05:0.05:0.2],'coldArgs',{}, ...
  'covariates',{'B','curvB'}, ...
  'vdfFilter',@(GM) GM.getTS('B').x.data < thrBx);
%%
stats1 = gmmCrossEventStatistics(listFiles(1:78),...
  'stats',{'bicmin','bicchord','l1'}, ...
  'thrL1',[0.05:0.05:0.2],'coldArgs',{}, ...
  'covariates',{'B','curvB'});
toc
% perEventMeans = accumarray(out.bicmin.pre.event,out.bicmin.pre.minT,[],@mean)
%%
statsM2 = gmmCrossEventStatistics(listFiles(1:end),...
  'stats',{'bicchord'});
%%
stats_chord2 = gmmCrossEventStatistics(listFiles(1:78),...
  'stats',{'bicchord','bicmin'});
%%
stats_chord2 = gmmCrossEventStatistics(listFiles(1:78),...
  'stats',{'bicchord'},'covariates',{'B','curvB'});
%%
stats_chord3 = gmmCrossEventStatistics(listFiles(1:78),...
  'stats',{'bicchord'},'covariates',{'B','curvB'}, ...
  'vdfFilter',@(GM) GM.getTS('B').x.data < thrBx);
%%
stats_chord4 = gmmCrossEventStatistics(listFiles(1:78),...
  'stats',{'bicchord'},'covariates',{'B','curvB'}, ...
  'vdfFilter',@(GM) GM.getTS('B').x.data < 3);
%%
tic
stats_ = gmmCrossEventStatistics(listFiles(1:10),...
  'stats',{'bicmin','bicchord','l1'}, ...
  'thrL1',[0.05:0.05:0.2],'coldArgs',{}, ...
  'covariates',{'B','curvB'}, ...
  'vdfFilter',@(GM) GM.getTS('B').x.data < thrBx);
toc
%% Figure, histogram of temperatures
h = setup_subplots(1,3,'vertical');
isub = 1;
stats = stats_chord2;

stat = "bicchord";
for M = [2 3 4]
iM = stats.(stat).(where).M==M;
Ni = sum(iM); 
for where = ["all"]
  hca = h(isub); isub = isub + 1;
  
  eT = logspace(1.6,4.2,40); xscale = 'log';
  histNorm = 'count';
  for im = 1:M
    data = stats.(stat).(where).Tiso;
    histogram(hca,data(iM,im),eT,'Normalization',histNorm);
    if im == 1; hold(hca,'on'); end    
  end
  irf_legend(hca,{"M = " + M, "nVDF = " + Ni}',[0.02 0.98],'color',[0 0 0; 0 0 0])
  hold(hca,'off');
  hca.XScale = xscale;
  % hca.XGrid = 'on'; hca.YGrid = 'on';
  hca.XLabel.String = 'T (eV)';
  hca.YLabel.String = histNorm;
  %hca.XTick = 0:20;
  hca.XLim = eT([1 end]);
  %irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.98])
end
end

%% Figure, M, minT, histogram, comparing pre post and all
h = setup_subplots(2,2,'horizontal');
isub = 1;

stats = stats_chord3;
where = 'pre';
%where = 'post';
where = 'all';
stat = 'bicchord';
selectM = 2;
iM = find(stats.(stat).(where).M==selectM);

%perEvent.pre.nVDFs = accumarray(stats.(method).pre.event,1,[],@sum);
%perEvent.post.nVDFs = accumarray(stats.(method).post.event,1,[],@sum);
perEvent.all.nVDFs = accumarray(stats.(stat).all.event,1,[],@sum);

if 0
hca = h(isub); isub = isub + 1;
histNorm = 'count';
histogram(hca,stats.(stat).(where).M(iM),'normalization',histNorm,'FaceColor','r','FaceAlpha',0.5)
hca.XLabel.String = 'M';
hca.YLabel.String = histNorm;
%hca.XTick = 0:20;
%hca.XLim = eT([1 end]);
%irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.98])
end

if 0 % T2 vs T1
hca = h(isub); isub = isub + 1;
scatter(hca,stats.(stat).(where).Tiso(iM,1),stats.(stat).(where).Tiso(iM,2),'*')
addBackground(hca,@(x,y)y./x,[1 2 5 10 20 50 100 200 500 1000],'ShowText','on');
hca.XScale = 'log';
hca.YScale = 'log';
hca.YLim(1) = 1e3; 
end

hca = h(isub); isub = isub + 1;
eT1 = logspace(1,4.0,30); yscale = 'log';
eT2 = logspace(log10(1e3),4.1,31); yscale = 'log';
[N edges mid loc] = histcn([stats.(stat).(where).Tiso(iM,1),stats.(stat).(where).Tiso(iM,2)],eT1,eT2);
fun = @log10;
pcolor(hca,mid{1:2},fun(N(:,:,ceil(end/2)))')
shading(hca,'flat')
hcb = colorbar(hca);
hcb.YLabel.String = char(fun) + "(Counts)";
colormap(hca,irf_colormap('magma'))
hca.XLabel.String = 'T_{cold} (eV)';
hca.YLabel.String = 'T_{hot} (eV)';
hca.XScale = yscale;
hca.YScale = yscale;
hca.XTick = 10.^(-1:4);
hca.YTick = [1000:1000:6000 8000 10000];%[1000 2000 5000 10000];
addBackground(hca,@(x,y)y./x,[1 2 5 10 20 50 100 200 500 1000],'ShowText','on');

hca = h(isub); isub = isub + 1;
eT = 0:100:3000; yscale = 'lin';
eT = logspace(1,log10(6000),21); yscale = 'log';
eW = 0:0.05:1;
%[N edges mid loc] = histcn([stats.(stat).(where).wMinT,stats.(stat).(where).minT],eW,eT);
[N edges mid loc] = histcn([stats.(stat).(where).minT(iM), stats.(stat).(where).wMinT(iM)],eT,eW);
%colormap(flipdim(irf_colormap(gca,"spectral"),1))
fun = @log10;
pcolor(hca,mid{1:2},fun(N(:,:,ceil(end/2)))')
shading(hca,'flat')
hcb = colorbar(hca);
hcb.YLabel.String = char(fun) + "(Counts)";
colormap(hca,irf_colormap('magma'))
hca.XScale = yscale;
hca.XTick = 10.^(-1:1:5);
%hca.XDir = "reverse";
%hca.YDir = "reverse";
hca.XLabel.String = 'T_{cold} (eV)';
hca.YLabel.String = 'w@T_{cold}';

if 0 % T2/T1 histogram
hca = h(isub); isub = isub + 1;
histNorm = 'cdf';
x = stats.(stat).(where).Tiso(iM,2)./stats.(stat).(where).Tiso(iM,1);
histogram(hca,x,logspace(0,3,10),'Normalization',histNorm)
hca.XScale = 'log';
end
if 0
hca = h(isub); isub = isub + 1;
histogram(hca,stats.(stat).(where).Tiso(iM,2)-stats.(stat).(where).Tiso(iM,1))
end

if 0
hca = h(isub); isub = isub + 1;
scatter(hca,stats.(stat).(where).Tiso(iM,1:end-1),stats.(stat).(where).Tiso(iM,2:end))
end

if 0
hca = h(isub); isub = isub + 1;
scatter(hca,stats.(stat).(where).vx(iM,:),stats.(stat).(where).vz(iM,:),'o','filled','MarkerFaceAlpha',0.3,'MarkerEdgeAlpha',0.2)
end
if 0
hca = h(isub); isub = isub + 1;
scatter(hca,stats.(stat).(where).vx(iM,2),stats.(stat).(where).vz(iM,1),'o','filled','MarkerFaceAlpha',0.3,'MarkerEdgeAlpha',0.2)
end

if 0 % histmap, vx1 vs vx2
hca = h(isub); isub = isub + 1;
eT = 0:50:1200; yscale = 'lin';
[N edges mid loc] = histcn([stats.(stat).(where).vx(iM,2), stats.(stat).(where).vx(iM,1)],eT,eT);
fun = @log10;
pcolor(hca,mid{1:2},fun(N(:,:,ceil(end/2)))')
shading(hca,'flat')
hcb = colorbar(hca);
hcb.YLabel.String = char(fun) + "(Counts)";
colormap(hca,irf_colormap('magma'))
hca.YLabel.String = 'v_{x1} (eV)';
hca.XLabel.String = 'v_{x2} (eV)';
end

if 1 % histmap, vz1 vs vz2
hca = h(isub); isub = isub + 1;
eT = 0:40:600; yscale = 'lin';
d1 = stats.(stat).(where).vz(iM,2);
d2 = stats.(stat).(where).vz(iM,1);
[N edges mid loc] = histcn([d2, d1],eT,eT);
fun = @log10;
pcolor(hca,mid{1:2},fun(N(:,:,ceil(end/2)))')
shading(hca,'flat')
hcb = colorbar(hca);
hcb.YLabel.String = char(fun) + "(Counts)";
colormap(hca,irf_colormap('magma'))
hca.XLabel.String = 'v_{z,cold} (eV)';
hca.YLabel.String = 'v_{z,hot} (eV)';

  addBackground(hca,@(x,y)y./x,1,'k')
end

for i = 1
  hca = h(isub); isub = isub + 1;
  e1 = 0:40:600; scale1 = 'lin';
  e2 = logspace(1.7,4.1,20); scale2 = 'log';
  [N edges mid loc] = histcn([stats.(stat).(where).vz(iM,i), stats.(stat).(where).Tiso(iM,i)],e1,e2);
  fun = @log10;
  pcolor(hca,mid{1:2},fun(N(:,:,ceil(end/2)))')
  shading(hca,'flat')
  hcb = colorbar(hca);
  hcb.YLabel.String = char(fun) + "(Counts)";
  colormap(hca,irf_colormap('magma'))
  hca.XLabel.String = 'v_{z,cold} (km/s)';
  hca.YLabel.String = 'T_{z,cold} (eV)';
  hca.XScale = scale1;
  hca.YScale = scale2;
end


if 0 % minT
hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:100:3000;
cT = eT(1:end-1)+0.5*diff(eT);
histNorm = 'count';
histogram(hca,stats.(stat).(where).minT(iM),eT,'FaceColor','r','FaceAlpha',0.5)
hold(hca,'off')
%plot(hca,cT,N.pre,cT,N.post)
%hca.XGrid = 'on';
%hca.YGrid = 'on';
hca.XMinorGrid = 'on';
hca.XLabel.String = 'T_{min} (eV)';
hca.YLabel.String = histNorm;
%irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.98])
end

if 0 % weight at minT
hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:0.05:1;
cT = eT(1:end-1)+0.5*diff(eT);
histNorm = 'count';
histogram(hca,stats.(stat).(where).wMinT(iM),eT,'FaceColor','r','FaceAlpha',0.5)
hold(hca,'off')
%plot(hca,cT,N.pre,cT,N.post)
%hca.XGrid = 'on';
%hca.YGrid = 'on';
%hca.XMinorGrid = 'on';
hca.XLabel.String = 'comp. weight @{min T}';
hca.YLabel.String = histNorm;
%irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.98])
end




%colormap(flipdim(irf_colormap(gca,"spectral"),1))
h(1).Title.String = {"nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs.all,stat};

colormap(irf_colormap(gca,"Blues"))


%% Figure, M, minT, histogram, comparing pre post and all
h = setup_subplots(3,2,'vertical');
isub = 1;


method = 'l1';
iL1 = 1;

perEvent.pre.nVDFs = accumarray(stats.(method).pre.event,1,[],@sum);
perEvent.post.nVDFs = accumarray(stats.(method).post.event,1,[],@sum);
perEvent.all.nVDFs = accumarray(stats.(method).all.event,1,[],@sum);


nDataPre = numel(stats.(method).pre.M);
nDataPost = numel(stats.(method).post.M);
nDataAll = numel(stats.(method).all.M);

hca = h(isub); isub = isub + 1;
N = struct('pre',[],'post',[],'all',[]);
eT = 0.5:1:8;
cT = eT(1:end-1)+0.5*diff(eT);
histNorm = 'pdf';
N.pre = histcounts(stats.(method).pre.M(:,iL1),eT,'Normalization',histNorm);
N.post = histcounts(stats.(method).post.M(:,iL1),eT,'Normalization',histNorm);
N.all = histcounts(stats.(method).all.M(:,iL1),eT,'Normalization',histNorm);
steps(hca,eT,N.pre,'LineWidth',1)
hold(hca,'on')
steps(hca,eT,N.post,'LineWidth',1)
steps(hca,eT,N.all,'LineWidth',1)
hold(hca,'off')
%plot(hca,0.5:1:8,N.pre,1:7,N.post)
hca.XGrid = 'on';
hca.YGrid = 'on';
hca.XLabel.String = 'M';
hca.YLabel.String = histNorm;
hca.XTick = 0:20;
hca.XLim = eT([1 end]);
irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.98])


hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:100:3000;
cT = eT(1:end-1)+0.5*diff(eT);
N = struct('pre',[],'post',[],'all',[]);
histNorm = 'count';
N.pre = histcounts(stats.(method).pre.minT(:,iL1),eT,'Normalization',histNorm);
N.post = histcounts(stats.(method).post.minT(:,iL1),eT,'Normalization',histNorm);
N.all = histcounts(stats.(method).all.minT(:,iL1),eT,'Normalization',histNorm);
steps(hca,eT,N.pre,'LineWidth',1)
hold(hca,'on')
steps(hca,eT,N.post,'LineWidth',1)
steps(hca,eT,N.all,'LineWidth',1)
hold(hca,'off')
%plot(hca,cT,N.pre,cT,N.post)
hca.XGrid = 'on';
hca.YGrid = 'on';
hca.XMinorGrid = 'on';
hca.XLabel.String = 'T_{min} (eV)';
hca.YLabel.String = histNorm;
irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.98])

hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:100:3000;
cT = eT(1:end-1)+0.5*diff(eT);
N = struct('pre',[],'post',[],'all',[]);
N.pre = histcounts(stats.(method).pre.minT(:,iL1),eT,'Normalization','cdf');
N.post = histcounts(stats.(method).post.minT(:,iL1),eT,'Normalization','cdf');
N.all = histcounts(stats.(method).all.minT(:,iL1),eT,'Normalization','cdf');
steps(hca,eT,N.pre,'LineWidth',1)
hold(hca,'on')
steps(hca,eT,N.post,'LineWidth',1)
steps(hca,eT,N.all,'LineWidth',1)
hold(hca,'off')
%plot(hca,cT,N.pre,cT,N.post)
hca.YLim(1) = 0;
hca.XGrid = 'on';
hca.YGrid = 'on';
hca.XMinorGrid = 'on';
%hca.XTick = 0:200:eT(end);
hca.XMinorTick = 'on';% 0:200:eT(end);
hca.XLabel.String = 'T_{min} (eV)';
hca.YLabel.String = 'CDF';
irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.1])
hca.YLim = [0 1];

hca = h(isub); isub = isub + 1; % delete(hca)
eT = linspace(0,100,4000);
eT = 0:100:2000;
cT = eT(1:end-1)+0.5*diff(eT);
N = struct('pre',[],'post',[],'all',[]);
histNorm = 'count';
N.pre = histcounts(perEvent.pre.nVDFs,eT,'Normalization',histNorm);
N.post = histcounts(perEvent.post.nVDFs,eT,'Normalization',histNorm);
N.all = histcounts(perEvent.all.nVDFs,eT,'Normalization',histNorm);
steps(hca,eT,N.pre,'LineWidth',1)
hold(hca,'on')
steps(hca,eT,N.post,'LineWidth',1)
steps(hca,eT,N.all,'LineWidth',1)
hold(hca,'off')
%plot(hca,cT,N.pre,cT,N.post)
hca.XGrid = 'on';
hca.YGrid = 'on';
hca.XMinorGrid = 'on';
hca.XLabel.String = 'nVDFs/event';
hca.YLabel.String = histNorm;
irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.98])



hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:0.05:1;
cT = eT(1:end-1)+0.5*diff(eT);
N = struct('pre',[],'post',[],'all',[]);
histNorm = 'count';
N.pre = histcounts(stats.(method).pre.wMinT(:,iL1),eT,'Normalization',histNorm);
N.post = histcounts(stats.(method).post.wMinT(:,iL1),eT,'Normalization',histNorm);
N.all = histcounts(stats.(method).all.wMinT(:,iL1),eT,'Normalization',histNorm);
steps(hca,eT,N.pre,'LineWidth',1)
hold(hca,'on')
steps(hca,eT,N.post,'LineWidth',1)
steps(hca,eT,N.all,'LineWidth',1)
hold(hca,'off')
%plot(hca,cT,N.pre,cT,N.post)
hca.YLim(1) = 0;
hca.XGrid = 'on';
hca.YGrid = 'on';
hca.XMinorGrid = 'on';
%hca.XTick = 0:200:eT(end);
hca.XMinorTick = 'on';% 0:200:eT(end);
hca.XLabel.String = 'weight @ T_{min}';
hca.YLabel.String = histNorm;
irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.9 0.98])

hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:0.05:1;
cT = eT(1:end-1)+0.5*diff(eT);
N = struct('pre',[],'post',[],'all',[]);
N.pre = histcounts(stats.(method).pre.wMinT(:,iL1),eT,'Normalization','cdf');
N.post = histcounts(stats.(method).post.wMinT(:,iL1),eT,'Normalization','cdf');
N.all = histcounts(stats.(method).all.wMinT(:,iL1),eT,'Normalization','cdf');
steps(hca,eT,N.pre,'LineWidth',1)
hold(hca,'on')
steps(hca,eT,N.post,'LineWidth',1)
steps(hca,eT,N.all,'LineWidth',1)
hold(hca,'off')
%plot(hca,cT,N.pre,cT,N.post)
hca.YLim(1) = 0;
hca.XGrid = 'on';
hca.YGrid = 'on';
hca.XMinorGrid = 'on';
%hca.XTick = 0:200:eT(end);
hca.XMinorTick = 'on';% 0:200:eT(end);
hca.XLabel.String = 'weight @ T_{min}';
hca.YLabel.String = 'CDF';
irf_legend(hca,{"pre-DF (N=" + stats.nVDFs.pre + ")","post-DF (N=" + stats.nVDFs.post + ")","all (N=" + stats.nVDFs.all + ")"}',[0.98 0.1])
hca.YLim = [0 1];

if strcmp(method,'l1')
  h(1).Title.String = {"nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs.all,method + " < " + stats.thrL1(iL1)};
else
  h(1).Title.String = {"nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs.all,method};
end

%% Figure, minT maxT --  pre post and all separately
h = setup_subplots(3,3,'vertical');
isub = 1;

stats = stats_chord3;

method = 'bicchord';
iL1 = 1;

perEvent.pre.M = accumarray(stats.(method).pre.event,1,[],@sum);
perEvent.post.M = accumarray(stats.(method).post.event,1,[],@sum);
perEvent.all.M = accumarray(stats.(method).all.event,1,[],@sum);


nDataPre = numel(stats.(method).pre.M);
nDataPost = numel(stats.(method).post.M);
nDataAll = numel(stats.(method).all.M);

marker = 'none';

for where = ["pre","post","all"]  
  hca = h(isub); isub = isub + 1;
  N = struct('bicmin',[],'bicchord',[],'l1',[]);
  eT = 0.5:1:8;
  cT = eT(1:end-1)+0.5*diff(eT);
  histNorm = 'pdf';
  N.bicmin.(where) = histcounts(stats.('bicmin').(where).M,eT,'Normalization',histNorm);
  N.bicchord.(where) = histcounts(stats.('bicchord').(where).M,eT,'Normalization',histNorm);
  for iL1 = 1:numel(stats.thrL1)
    N.l1.(where)(:,iL1) = histcounts(stats.('l1').(where).M(:,iL1),eT,'Normalization',histNorm);
  end
  if 0 % plot as steps
    steps(hca,eT,N.bicmin.(where),'LineWidth',1)
    hold(hca,'on')
    steps(hca,eT,N.bicchord.(where),'LineWidth',1)
    for iL1 = 1:numel(stats.thrL1)
      steps(hca,eT,N.l1.(where)(:,iL1),'LineWidth',1)
    end
  else % plot line  
    plot(hca,cT,N.bicmin.(where),'LineWidth',1,'Marker',marker)
    hold(hca,'on')
    plot(hca,cT,N.bicchord.(where),'LineWidth',1,'Marker',marker)
    for iL1 = 1:numel(stats.thrL1)
      plot(hca,cT,N.l1.(where)(:,iL1),'LineWidth',1,'Marker',marker)
    end
  end
  hold(hca,'off')
  %plot(hca,0.5:1:8,N.pre,1:7,N.post)
  hca.XGrid = 'on';
  hca.YGrid = 'on';
  hca.XLabel.String = 'M';
  hca.XLabel.String = 'Number of components';
  hca.YLabel.String = histNorm;
  hca.XTick = 0:20;
  hca.XLim = eT([1 end]);
  irf_legend(hca,cat(2,"bicmin","bicchord","L1<" + stats.thrL1)',[1.02 0.98])
  hca.Title.String = {"nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs.(where) + ", where = " + where};
  
  
  hca = h(isub); isub = isub + 1;
  N = struct('bicmin',[],'bicchord',[],'l1',[]);
  eT = 0:100:3000;
  cT = eT(1:end-1)+0.5*diff(eT);
  histNorm = 'cdf';
  N.bicmin.(where) = histcounts(stats.('bicmin').(where).minT,eT,'Normalization',histNorm);
  N.bicchord.(where) = histcounts(stats.('bicchord').(where).minT,eT,'Normalization',histNorm);
  for iL1 = 1:numel(stats.thrL1)
    N.l1.(where)(:,iL1) = histcounts(stats.('l1').(where).minT(:,iL1),eT,'Normalization',histNorm);
  end
  steps(hca,eT,N.bicmin.(where),'LineWidth',1)
  hold(hca,'on')
  steps(hca,eT,N.bicchord.(where),'LineWidth',1)
  for iL1 = 1:numel(stats.thrL1)
    steps(hca,eT,N.l1.(where)(:,iL1),'LineWidth',1)
  end
  hold(hca,'off')
  %plot(hca,0.5:1:8,N.pre,1:7,N.post)
  hca.XGrid = 'on';
  hca.YGrid = 'on';
  %hca.XLabel.String = 'T_{min} (eV)';
  hca.XLabel.String = 'Temperature of coldest component (eV)';
  hca.YLabel.String = histNorm;
  %hca.XTick = 0:20;
  hca.XTick = 0:400:eT(end);
  hca.XLim = eT([1 end]);
  irf_legend(hca,cat(2,"bicmin","bicchord","L1<" + stats.thrL1)',[1.02 0.98])
  hca.XTickLabelRotation = 0;
  %hca.XLim = [0 2000];
  hca.YTick = 0:0.2:1;
  hca.YLim = [0 1];
  %hca.XMinorGrid = "on";
  % labels = hca.XTickLabels;
  % emptylbs = cellfun(@(x) '',labels,'UniformOutput',false);
  % labels(2:2:end) = emptylbs(2:2:end);
  % hca.XTickLabels = labels;
  % labels = hca.YTickLabels;
  % emptylbs = cellfun(@(x) '',labels,'UniformOutput',false);
  % labels(2:2:end) = emptylbs(2:2:end);
  % hca.YTickLabels = labels;

  hca = h(isub); isub = isub + 1;
  N = struct('bicmin',[],'bicchord',[],'l1',[]);
  eT = 0:500:10000;
  cT = eT(1:end-1)+0.5*diff(eT);
  histNorm = 'cdf';
  N.bicmin.(where) = histcounts(stats.('bicmin').(where).maxT,eT,'Normalization',histNorm);
  N.bicchord.(where) = histcounts(stats.('bicchord').(where).maxT,eT,'Normalization',histNorm);
  for iL1 = 1:numel(stats.thrL1)
    N.l1.(where)(:,iL1) = histcounts(stats.('l1').(where).maxT(:,iL1),eT,'Normalization',histNorm);
  end
  steps(hca,eT,N.bicmin.(where),'LineWidth',1)
  hold(hca,'on')
  steps(hca,eT,N.bicchord.(where),'LineWidth',1)
  for iL1 = 1:numel(stats.thrL1)
    steps(hca,eT,N.l1.(where)(:,iL1),'LineWidth',1)
  end
  hold(hca,'off')
  %plot(hca,0.5:1:8,N.pre,1:7,N.post)
  hca.XGrid = 'on';
  hca.YGrid = 'on';
  %hca.XLabel.String = 'T_{min} (eV)';
  hca.XLabel.String = 'Temperature of hottest component (eV)';
  hca.YLabel.String = histNorm;
  %hca.XTick = 0:20;
  %hca.XTick = 0:400:eT(end);
  hca.XLim = eT([1 end]);
  irf_legend(hca,cat(2,"bicmin","bicchord","L1<" + stats.thrL1)',[1.02 0.98])
  hca.XTickLabelRotation = 0;
  %hca.XLim = [0 2000];
  hca.YTick = 0:0.2:1;
  if strcmp(histNorm,'cdf'); hca.YLim = [0 1]; end
end
compact_panels(h,0.1,0.08,1); drawnow; compact_panels(h,0.1,0.08,1)

%% Figure, nColdComp  --  pre post and all separately
h = setup_subplots(3,4,'vertical');
isub = 1;


method = 'l1';
iL1 = 1;

perEvent.pre.M = accumarray(stats.(method).pre.event,1,[],@sum);
perEvent.post.M = accumarray(stats.(method).post.event,1,[],@sum);
perEvent.all.M = accumarray(stats.(method).all.event,1,[],@sum);


nDataPre = numel(stats.(method).pre.M);
nDataPost = numel(stats.(method).post.M);
nDataAll = numel(stats.(method).all.M);

marker = 'none';

for where = ["pre","post","pre5s","post5s"]  
  hca = h(isub); isub = isub + 1;
  N = struct('bicmin',[],'bicchord',[],'l1',[]);
  eT = 0.5:1:8;
  cT = eT(1:end-1)+0.5*diff(eT);
  histNorm = 'pdf';
  N.bicmin.(where) = histcounts(stats.('bicmin').(where).M,eT,'Normalization',histNorm);
  N.bicchord.(where) = histcounts(stats.('bicchord').(where).M,eT,'Normalization',histNorm);
  for iL1 = 1:numel(stats.thrL1)
    N.l1.(where)(:,iL1) = histcounts(stats.('l1').(where).M(:,iL1),eT,'Normalization',histNorm);
  end
  if 0 % plot as steps
    steps(hca,eT,N.bicmin.(where),'LineWidth',1)
    hold(hca,'on')
    steps(hca,eT,N.bicchord.(where),'LineWidth',1)
    for iL1 = 1:numel(stats.thrL1)
      steps(hca,eT,N.l1.(where)(:,iL1),'LineWidth',1)
    end
  else % plot line  
    plot(hca,cT,N.bicmin.(where),'LineWidth',1,'Marker',marker)
    hold(hca,'on')
    plot(hca,cT,N.bicchord.(where),'LineWidth',1,'Marker',marker)
    for iL1 = 1:numel(stats.thrL1)
      plot(hca,cT,N.l1.(where)(:,iL1),'LineWidth',1,'Marker',marker)
    end
  end
  hold(hca,'off')
  %plot(hca,0.5:1:8,N.pre,1:7,N.post)
  hca.XGrid = 'on';
  hca.YGrid = 'on';
  hca.XLabel.String = 'M';
  hca.XLabel.String = 'Number of components';
  hca.YLabel.String = histNorm;
  hca.XTick = 0:20;
  hca.XLim = eT([1 end]);
  irf_legend(hca,cat(2,"bicmin","bicchord","L1<" + stats.thrL1)',[1.02 0.98])
  hca.Title.String = {"nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs.(where) + ", where = " + where};
  
  
  hca = h(isub); isub = isub + 1;
  N = struct('bicmin',[],'bicchord',[],'l1',[]);
  eT = -0.5:1:3;
  cT = eT(1:end-1)+0.5*diff(eT);
  histNorm = 'pdf';
  N.bicmin.(where) = histcounts(stats.('bicmin').(where).nCold,eT,'Normalization',histNorm);
  N.bicchord.(where) = histcounts(stats.('bicchord').(where).nCold,eT,'Normalization',histNorm);
  for iL1 = 1:numel(stats.thrL1)
    N.l1.(where)(:,iL1) = histcounts(stats.('l1').(where).nCold(:,iL1),eT,'Normalization',histNorm);
  end
  steps(hca,eT,N.bicmin.(where),'LineWidth',1)
  hold(hca,'on')
  steps(hca,eT,N.bicchord.(where),'LineWidth',1)
  for iL1 = 1:numel(stats.thrL1)
    steps(hca,eT,N.l1.(where)(:,iL1),'LineWidth',1)
  end
  hold(hca,'off')
  %plot(hca,0.5:1:8,N.pre,1:7,N.post)
  hca.XGrid = 'on';
  hca.YGrid = 'on';
  %hca.XLabel.String = 'T_{min} (eV)';
  hca.XLabel.String = 'nColdComp';
  hca.YLabel.String = histNorm;
  %hca.XTick = 0:20;
  %hca.XTick = 0:400:eT(end);
  hca.XLim = eT([1 end]);
  irf_legend(hca,cat(2,"bicmin","bicchord","L1<" + stats.thrL1)',[1.02 0.98])
  hca.XTickLabelRotation = 0;
  %hca.XLim = [0 2000];
  hca.YTick = 0:0.2:1;
  hca.YLim = [0 1];

  
end
%compact_panels(h,0.1,0.08,1); drawnow; compact_panels(h,0.1,0.08,1)

%% Figure, comparing bicmin, bicchord, L1.  --  pre post and all separately

 %sdf
method = 'l1';
iL1 = 1;
clear perEvent;
perEvent.pre.M = accumarray(stats.(method).pre.event,1,[],@sum);
perEvent.post.M = accumarray(stats.(method).post.event,1,[],@sum);
perEvent.all.M = accumarray(stats.(method).all.event,1,[],@sum);
%prctile25 = @(x)prctile(x,25);
for stat = ["bicmin","bicchord","l1"]
  for where = ["pre","post","all"]
    for quantity = ["minT"]
      for fun = {@min,@median,@mean,@max,@prctile10,@prctile25}
        switch stat
          case 'l1'
            clear arr
            for iL1 = 1:numel(stats.thrL1)
              arr(:,iL1) = accumarray(stats.(stat).(where).event,stats.(stat).(where).(quantity)(:,iL1),[],fun{:});
            end
            perEvent.(stat).(where).(char(fun{:})).(quantity) = arr;
          otherwise
            perEvent.(stat).(where).(char(fun{:})).(quantity) = accumarray(stats.(stat).(where).event,stats.(stat).(where).(quantity),[],fun{:});
        end
      end
    end
  end
end


nDataPre = numel(stats.(method).pre.M);
nDataPost = numel(stats.(method).post.M);
nDataAll = numel(stats.(method).all.M);


h = setup_subplots(3,4,'vertical');
isub = 1;

marker = 'none';

fun = "median";
for fun = ["median","mean","prctile10","prctile25"]  
for where = ["pre","post","all"]  
  
  hca = h(isub); isub = isub + 1;
  N = struct('bicmin',[],'bicchord',[],'l1',[]);
  eT = 0:100:3000;
  cT = eT(1:end-1)+0.5*diff(eT);
  histNorm = 'cdf';
  N.bicmin.(where) = histcounts(perEvent.('bicmin').(where).(fun).minT,eT,'Normalization',histNorm);
  N.bicchord.(where) = histcounts(perEvent.('bicchord').(where).(fun).minT,eT,'Normalization',histNorm);
  for iL1 = 1:numel(stats.thrL1)
    N.l1.(where)(:,iL1) = histcounts(perEvent.('l1').(where).(fun).minT(:,iL1),eT,'Normalization',histNorm);
  end
  steps(hca,eT,N.bicmin.(where),'LineWidth',1)
  hold(hca,'on')
  steps(hca,eT,N.bicchord.(where),'LineWidth',1)
  for iL1 = 1:numel(stats.thrL1)
    steps(hca,eT,N.l1.(where)(:,iL1),'LineWidth',1)
  end
  hold(hca,'off')
  %plot(hca,0.5:1:8,N.pre,1:7,N.post)
  hca.XGrid = 'on';
  hca.YGrid = 'on';
  hca.Title.String = "where = " + where;
  %hca.XLabel.String = 'T_{min} (eV)';
  %hca.XLabel.String = sprintf('%s temperature of coldest component per event (eV)',char(fun));
  hca.XLabel.String = sprintf('Per-event %s T_{coldest} (eV)',char(fun));
  hca.YLabel.String = histNorm;
  %hca.XTick = 0:20;
  hca.XTick = 0:400:eT(end);
  hca.XLim = eT([1 end]);
  irf_legend(hca,cat(2,"bicmin","bicchord","L1<" + stats.thrL1)',[1.02 0.98])
  hca.XTickLabelRotation = 0;
  %hca.XLim = [0 2000];
  hca.YTick = 0:0.2:1;
  hca.YLim = [0 1];
  %hca.XMinorGrid = "on";
  % labels = hca.XTickLabels;
  % emptylbs = cellfun(@(x) '',labels,'UniformOutput',false);
  % labels(2:2:end) = emptylbs(2:2:end);
  % hca.XTickLabels = labels;
  % labels = hca.YTickLabels;
  % emptylbs = cellfun(@(x) '',labels,'UniformOutput',false);
  % labels(2:2:end) = emptylbs(2:2:end);
  % hca.YTickLabels = labels;
end
end
%compact_panels(h,0.1,0.08,1); drawnow; compact_panels(h,0.1,0.08,1)















%% Figure, M, minT, histogram, comparing bicmin and bicchord
h = setup_subplots(3,2,'vertical');
isub = 1;

where = 'post';
iL1 = 1;

hca = h(isub); isub = isub + 1;
nData = numel(stats.bicmin.(where).M);
histogram(hca,stats.bicmin.(where).M,0.5:1:8,'Normalization','pdf')
hold(hca,'on')
histogram(hca,stats.bicchord.(where).M,0.5:1:8,'Normalization','pdf')
hold(hca,'off')
hca.XLabel.String = 'Number of components';
hca.YLabel.String = 'Counts';
hca.Title.String = "nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs.(where);
irf_legend(hca,{'BIC: min','BIC: chord'}',[0.02 0.98])


hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:200:5000;
%eT = logspace(1.5,4,10);
nData = numel(stats.bicmin.(where).minT);
histogram(hca,stats.bicmin.(where).minT,eT,'Normalization','pdf')
hold(hca,'on')
histogram(hca,stats.bicchord.(where).minT,eT,'Normalization','pdf')
hold(hca,'off')
%hca.XScale = 'log';
hca.XLabel.String = 'min(T) (eV)';
hca.YLabel.String = 'Counts';
irf_legend(hca,{'BIC: min','BIC: chord'}',[0.98 0.98])

hca = h(isub); isub = isub + 1;
eT = linspace(0,100,4000);
eT = 0:200:5000;
%eT = logspace(1.5,4,10);
nData = numel(stats.bicmin.(where).minT);
histogram(hca,stats.bicmin.(where).minT,eT,'Normalization','cdf')
hold(hca,'on')
histogram(hca,stats.bicchord.(where).minT,eT,'Normalization','cdf')
hold(hca,'off')
%hca.XScale = 'log';
hca.XLabel.String = 'min(T) (eV)';
hca.YLabel.String = 'Counts';
irf_legend(hca,{'BIC: min','BIC: chord'}',[0.02 0.98])


hca = h(isub); isub = isub + 1;
%eT = linspace(0,100,4000);
%eW = 0:0.05:1;
%nData = numel(stats.M_bicmin);
boxchart(hca,stats.('bicmin').(where).M(:,iL1)-0.15,stats.('bicmin').(where).minT(:,iL1))
hold(hca,'on')
boxchart(hca,stats.('bicchord').(where).M(:,iL1)+0.15,stats.('bicchord').(where).minT(:,iL1))
hold(hca,'off')
hca.XLabel.String = 'M';
hca.YLabel.String = 'min(T) (eV)';
%hca.XScale = 'log'; hca.XLim(1) = 0.001;
hca.YScale = 'log'; hca.YLim(1) = 10;
%hca.Title.String = "nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs;
irf_legend(hca,{'BIC: min','BIC: chord'}',[1.02 0.98])
hca.Box = 'on';

if 1
hca = h(isub); isub = isub + 1;
%eT = linspace(0,100,4000);
%eW = 0:0.05:1;
%nData = numel(stats.M_bicmin);
boxchart(hca,stats.('bicmin').(where).M(:,iL1)-0.15,stats.('bicmin').(where).wMinT(:,iL1))
hold(hca,'on')
boxchart(hca,stats.('bicchord').(where).M(:,iL1)+0.15,stats.('bicchord').(where).wMinT(:,iL1))
hold(hca,'off')
hca.XLabel.String = 'M';
hca.YLabel.String = 'Weight @min(T) (eV)';
%hca.XScale = 'log'; hca.XLim(1) = 0.001;
%hca.YScale = 'log'; hca.YLim(1) = 0.01;
%hca.Title.String = "nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs;
irf_legend(hca,{'BIC: min','BIC: chord'}',[1.02 0.98])
hca.Box = 'on';
end

if 1 %  (n,T)@min(T), scatter
  hca = h(isub); isub = isub + 1;
  %eT = linspace(0,100,4000);
  %eW = 0:0.05:1;
  %nData = numel(stats.M_bicmin);  
  scatter(hca,stats.('bicmin').(where).wMinT(:,iL1),stats.('bicmin').(where).minT(:,iL1),'.')
  hold(hca,'on')
  scatter(hca,stats.('bicchord').(where).wMinT(:,iL1),stats.('bicchord').(where).minT(:,iL1),'.')
  hold(hca,'off')
  hca.XLabel.String = 'Weight @min(T)';
  hca.YLabel.String = 'min(T) (eV)';
  hca.XScale = 'log'; hca.XLim(1) = 0.001;
  hca.YScale = 'log'; hca.YLim(1) = 10;
  %hca.Title.String = "nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs;
  irf_legend(hca,{'BIC: min','BIC: chord'}',[0.02 0.98])
  hca.Box = 'on';
end

if 0 %  (n,T)@min(T), contour
  hca = h(isub); isub = isub + 1;
  eT = linspace(0,1e3,20);
  eW = 0.00:0.05:1;
  eT = logspace(1,4,20);
  eW = logspace(-3,0,21);
  
  nData = numel(stats.M_bicmin);
  [N edges mid loc] = histcn([stats.nMinT_bicmin,stats.minT_bicmin], eW, eT);
  contour(hca,mid{1},mid{2},N',17,'b','LineWidth',1)
  hold(hca,'on')
  [N edges mid loc] = histcn([stats.nMinT_bicchord,stats.minT_bicchord], eW, eT);
  contour(hca,mid{1},mid{2},N',17,'r','LineWidth',1)
  %scatter(hca,out.nMinT_bicchord,out.minT_bicchord,'.')
  hold(hca,'off')
  hca.XLabel.String = 'Weight @min(T)';
  hca.YLabel.String = 'min(T) (eV)';
  hca.XScale = 'log'; %hca.XLim(1) = 0.001;
  hca.YScale = 'log'; %hca.YLim(1) = 10;
  hca.XLim = eW([1 end]);
  hca.YLim = eT([1 end]);
  hca.Title.String = "nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs;
  irf_legend(hca,{'BIC: min','BIC: chord'}',[0.02 0.98])
  hca.Box = 'on';
end


h(1).Title.String = "nEvents = " + stats.nEvents + ", nVDFs = " + stats.nVDFs.(where) + ", region = " + where;

%% Figure, curvature, all
units = irf_units;
%for where = ["per5s","post4s"]
%h = setup_subplots(3,2);
t = tiledlayout(3,2);
t.Title.String = 'Spacercaft frame | Coldest population';
h = t.Children;
isub = 1;

stats = stats_chord3;
where = "all";

curvB = stats.cov.(where).curvB;
curvBabs = vecnorm(curvB,1,2); % 1/km
R_B_km = 1./curvBabs; % km
R_B = R_B_km; % m
B = stats.cov.(where).B;
Babs = vecnorm(B,1,2); % nT
w_c = Babs*1e-9*units.e/units.mp; % rad/s

%hca = h(isub); isub = isub + 1;
hca = nexttile;
histogram(hca,B(:,1),linspace(0,10,20))
%hca.XScale = 'log';
hca.XLabel.String = 'B_x (nT)';

%hca = h(isub); isub = isub + 1;
hca = nexttile;
histogram(hca,R_B,logspace(1.1,5,30))
hca.XScale = 'log';
hca.XLabel.String = 'R_B (km)';
hca.XTick = 10.^(0:5);

for stat = "bicchord" %["bicmin","bicchord","l1"]
  e1 = linspace(0,5000,15);
  e2 = linspace(0,5000,16);
  xx = stats.(stat).(where).Ekin;
  yy = stats.(stat).(where).Eint;
  E = (1*xx + 1*yy); % eV
  v = sqrt(2*E*units.eV/units.mp)*1e-3; % km/s
  rho = v./w_c; % km
  %v = E;
  m = units.mp;
  for i = 1:size(xx,2)
    %hca = h(isub); isub = isub + 1;
    hca = nexttile;
    histogram(hca,E(:,i),logspace(2.5,4.5,15))
    hca.XLabel.String = 'E = E_{int} + E_{kin}';
    hca.XScale = 'log';

    %hca = h(isub); isub = isub + 1;
    hca = nexttile;
    histogram(hca,rho(:,i),logspace(1.8,4,25))
    hca.XLabel.String = '\rho (km)';
    hca.XScale = 'log';


    hca = nexttile;
    %hca = h(isub); isub = isub + 1;
    %scatter(hca,R_B,rho,'.')
    [N edges mid loc] = histcn([rho R_B],logspace(1,5,20),logspace(0,6,21));
    fun = @log10;
    pcolor(hca,mid{1:2},fun(N(:,:,ceil(end/2)))')
    shading(hca,'flat')
    hca.XScale = 'log';
    hca.YScale = 'log';
    hca.XTick = 10.^(0:15);
    hca.YTick = 10.^(0:15);
    addBackground(hca,@(x,y)sqrt(y./x),[0.1 0.3 1 3 10],'ShowText','on','spacing','log') % R_B/rho
    colormap(irf_colormap(gca,"Blues"))
    hca.XLabel.String = '\rho (km)';
    hca.YLabel.String = 'R_B (km)';
    hca.Box = "on";
    hca.Layer = "top";
    irf_legend(hca,'magnetized',[0.02 0.98],'k')
    irf_legend(hca,'de-magnetized',[0.98 0.05],'k')
    irf_legend(hca,'\kappa = ',[0.02 0.05],'k')
    %hca.Title.String = 'kappa space';


    
    %kappa = sqrt(R_B.*w_c*sqrt(m/2)./sqrt(E(:,i)*units.eV)).^1;
    kappa = sqrt(R_B./rho);
    hca = nexttile;
    %hca = h(isub); isub = isub + 1;
    histNorm = 'cdf';
    histogram(hca,kappa,logspace(-2,2,20),'Normalization',histNorm)
    hca.XLabel.String = '\kappa = (R_B/\rho)^{1/2}';
    %hca.XLabel.Interpreter = 'tex';
    hca.YLabel.String = histNorm;
    %hca.XLim = [0 6];
    hca.XScale = 'log';
    hca.XTick = 10.^(-2:2);
    hca.XGrid = 'on';
    hca.YGrid = 'on';
    

    %histogram(hca,v(:,i))
    %scatter(hca,kappa,stats.(stat).(where).minT(:,i))
    %[N,~,mid,~ ] = histcn([xx(:,i),yy(:,1)],e1,e2);
    %pcolor(hca,mid{1:2},log10(N(:,:,ceil(end/2)))')
    %shading(hca,'flat')
    %colorbar(hca)      
    %addBackground(hca,@(x,y)y./x,1,'linewidth',1);
    %addBackground(hca,@(x,y)sqrt(x.^2 + y.^2),0:1000:10000);
    %hca.XLabel.String = 'E_{bulk}';
    %hca.YLabel.String = 'E_{th}';
    % if strcmp(stat,'l1')
    %   hca.Title.String = "nEvents=" + stats.nEvents + "nVDFs=" + stats.nVDFs.(where) + ", " + stat + "<" + stats.thrL1(i) + ", where=" + where;
    % else
    %   hca.Title.String = "nEvs=" + stats.nEvents + ", nVDFs=" + stats.nVDFs.(where) + ", " + stat + ", where=" + where;
    % end
  end
  
    
end

%% Figure, curvature 2, all
%for where = ["per5s","post4s"]
h = setup_subplots(2,1);
isub = 1;

stats = stats_chord3;
where = "post";
datafun = @log10;
for where = ["pre","post"]
for stat = "bicchord"% ["bicmin","bicchord","l1"]
  e1 = linspace(0,8000,15);
  e2 = linspace(0,8000,16);
  xx = stats.(stat).(where).Ekin;
  yy = stats.(stat).(where).Eint;
  E = xx + yy;
  % curvB = stats.cov.(where).curvB;
  % curvBabs = vecnorm(curvB,1,2);
  % R_B = 1./curvBabs;
  % w_c = stats.cov.(where).B*units.mp/units.e;
  % m = units.mp;
  % kappa = R_B.*w_c*sqrt(m/2)./sqrt(E);
  for i = 1:size(xx,2)
    hca = h(isub); isub = isub + 1;
    [N,~,mid,~ ] = histcn([xx(:,i),yy(:,1)],e1,e2);
    pcolor(hca,mid{1:2},datafun(N(:,:,ceil(end/2)))')
    shading(hca,'flat')
    hcb = colorbar(hca); hcb.Label.String = char(datafun) + " counts";
    addBackground(hca,@(x,y)y./x,1,'linewidth',1);
    addBackground(hca,@(x,y)sqrt(x.^2 + y.^2),0:1000:10000);
    hca.XLabel.String = 'E_{kin}';
    hca.YLabel.String = 'E_{int}';
    hca.Box = 'on';
    hca.Layer = 'top';
    if strcmp(stat,'l1')
      hca.Title.String = "nEvents=" + stats.nEvents + "nVDFs=" + stats.nVDFs.(where) + ", " + stat + "<" + stats.thrL1(i) + ", where=" + where;
    else
      hca.Title.String = "nEvs=" + stats.nEvents + ", nVDFs=" + stats.nVDFs.(where) + ", " + stat + ", where=" + where;
    end
  end
end 
end


%% Figure, per M grouping

iL1 = 1;
clear perM arr;
perM.uM = 1:7;
perM.pre.nVDFs = accumarray(stats.(method).pre.event,1,[],@sum);
perM.post.nVDFs = accumarray(stats.(method).post.event,1,[],@sum);
perM.all.nVDFs = accumarray(stats.(method).all.event,1,[],@sum);

for stat = ["bicmin","bicchord","l1"]
  for where = ["pre","post","all","pre5s","post5s"]
    for quantity = ["M","minT"]
      for fun = {@min,@median,@mean,@max,@prctile10,@prctile25}
        switch stat
          case 'l1'
            clear arr
            for iL1 = 1:numel(stats.thrL1)
              arr(:,iL1) = accumarray(stats.(stat).(where).M(:,iL1),stats.(stat).(where).(quantity)(:,iL1),[max(perM.uM) 1],fun{:});
            end
            perM.(stat).(where).(char(fun{:})).(quantity) = arr;
          otherwise
            perM.(stat).(where).(char(fun{:})).(quantity) = accumarray(stats.(stat).(where).M,stats.(stat).(where).(quantity),[],fun{:});
        end
      end
    end
  end
end