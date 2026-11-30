%% Load data
c_eval('ePDist? = mms.get_data(''PDe_fpi_brst_l2'',tint,?);',ic)
c_eval('gseVexB? = cross(gseVe?*1e3,gseB?.resample(gseVe?.time)*1e-9)*1e3; gseVexB?.units = '''';',ic) % mV/m

%% Prepare data
% Reduce 1D distributions
%c_eval('fi?_L = PD_clean.reduce(''1D'',L);',ic)
ePD_clean = ePDist3.elim([100 Inf]);
c_eval('fe?_L = ePD_clean.reduce(''1D'',tsLdsl3,''scpot'',scPot3);',ic)
c_eval('fe?_N = ePD_clean.reduce(''1D'',tsNdsl3,''scpot'',scPot3);',ic)
c_eval('fe?_N_vint = ePD_clean.reduce(''1D'',tsNdsl3,''scpot'',scPot3,"vint",10e3*[0 1]);',ic)
c_eval('fe?_M = ePD_clean.reduce(''1D'',tsMdsl3,''scpot'',scPot3);',ic)
c_eval('fe?_M_vint = ePD_clean.reduce(''1D'',tsMdsl3,''scpot'',scPot3,"vint",10e3*[0 1]);',ic)
c_eval('fi?_M = PD_clean.reduce(''1D'',tsMdsl3);',ic)
c_eval('fi?_M_scpot = PD_clean.reduce(''1D'',tsMdsl3,''scpot'',scPot3);',ic)
%c_eval('fi?_N = PD_clean.reduce(''1D'',N);',ic)

%% Calculate density from reduced vdfs
dv = diff(fe3_M.depend{1}(1,:),1,2)*1e3; % m/s
n_vint = sum(fe3_M_vint.data,2)*dv(1); % m^-3
n_vint = n_vint*1e-6; % cm^-3
n_ = sum(fe3_M.data,2)*dv(1);
n_ = n_*1e-6; % cm^-3
n_red_vint = irf.ts_scalar(fe3_M.time,n_vint);
n_red_ = irf.ts_scalar(fe3_M.time,n_);

%% Figure: Overview


h = irf_plot(4);
%c_eval('h(?).Position(2) = h(?).Position(2)-0.05;',1:numel(h))
c_eval('h(?).Position(1) = h(?).Position(1)-0.04;',1:numel(h))
fontsize = 12;
color_nan = [0.9 0.9 0.9]-0.1;
color_nan = [0.9 0.9 0.9]+0.1;

if 1 % B gse
  hca = irf_panel('B LMN');
  set(hca,'ColorOrder',mms_colors('xyza'))  
  c_eval('irf_plot(hca,{mvaB?.x,mvaB?.y,mvaB?.z},''comp'');',ic)
  hca.YLabel.String = {'B','(nT)'};
  set(hca,'ColorOrder',mms_colors('xyza'))
  irf_legend(hca,{'x','y','z'}',[1.02 0.98],'fontsize',fontsize);
end 
if 1 % Ve
  hca = irf_panel('Ve LMN');
  set(hca,'ColorOrder',mms_colors('xyza'))
  scale = 1e3;
  c_eval('irf_plot(hca,{mvaVe?.x.tlim(tint)/scale,mvaVe?.y.tlim(tint)/scale,mvaVe?.z.tlim(tint)/scale},''comp'');',ic)  
  
  hca.YLabel.String = {'v_e','(10^3 km/s)'};
  set(hca,'ColorOrder',mms_colors('xyza'))
  irf_legend(hca,{'x','y','z'}',[1.02,0.98],'fontsize',fontsize);
end
if 0 % Vi
  hca = irf_panel('Vi LMN');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('irf_plot(hca,{mvaVi?.x.tlim(tint),mvaVi?.y.tlim(tint),mvaVi?.z.tlim(tint)},''comp'');',ic)  
  hold(hca,'on')
  %c_eval('irf_plot(hca,{mvaVExB?.resample(mvaVi?).x.tlim(tint),mvaVExB?.resample(mvaVi?).y.tlim(tint),mvaVExB?.resample(mvaVi?).z.tlim(tint)},''comp'');',ic)  
  hold(hca,'off')
  hca.YLabel.String = {'v_i','(km/s)'};
  set(hca,'ColorOrder',mms_colors('xyza'))
  irf_legend(hca,{'L','M','N'}',[1.02,0.98],'fontsize',fontsize);
end

if 1 % E and vexB lmn
  hca = irf_panel('E LMN ');
  set(hca,'ColorOrder',mms_colors('xyz'))  
  fhighE = 10;
  comp = 'y';
  %EVexB = mveE;
  %mvaE?.filt(0,fhighE,[],5).(comp)
  plE = mvaE3.resample(gseVexB3);
  plEpr = plE + mvaVexB3;
  nmm = 1;
  c_eval('irf_plot(hca,{plE.(comp).movmean(nmm),mvaVexB?.(comp).movmean(nmm)},''comp'');',ic)
  hold(hca,'on')
  irf_patch(hca,{plEpr.(comp).movmean(nmm),0})
  hold(hca,'off')
  hca.YLabel.String = {'E_y','(mV/m)'};
  set(hca,'ColorOrder',mms_colors('xyz'))
  irf_legend(hca,{'E','v_exB','E+v_exB'}',[1.02 0.98],'fontsize',fontsize);
  %irf_legend(hca,{sprintf('< %g Hz',fhighE)},[0.98 0.1],'fontsize',fontsize-2,'color','k');
  
  hca.YLim = 0.99*[-6 5];
end 
if 0 % E lmn
  hca = irf_panel('E LMN ');
  set(hca,'ColorOrder',mms_colors('xyza'))  
  fhighE = 10;
  c_eval('irf_plot(hca,{mvaE?.filt(0,fhighE,[],5).x,mvaE?.filt(0,fhighE,[],5).y,mvaE?.filt(0,fhighE,[],5).z,mvaVixB?.z},''comp'');',ic)
  %hold(hca,'on')
  %c_eval('irf_plot(hca,{mvaVixB?.z},''comp'');',ic)
  %hold(hca,'off')
  hca.YLabel.String = {'E','(mV/m)'};
  set(hca,'ColorOrder',mms_colors('xyza'))
  irf_legend(hca,{'L','M','N'},[0.98 0.98],'fontsize',fontsize);
  irf_legend(hca,{sprintf('< %g Hz',fhighE)},[0.98 0.1],'fontsize',fontsize-2,'color','k');
end 

if 0 % dEFlux ion
  hca = irf_panel('ion dEF omni');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('irf_spectrogram(hca,iPDist?.deflux.omni.specrec,''donotfitcolorbarlabel'');',ic)  
  hca.YScale = 'log'; 
  hca.YLabel.String = {'E_i','(eV)'};
end
if 0 % dEFlux ion
  hca = irf_panel('ion dEF omni');
  set(hca,'ColorOrder',mms_colors('xyza'))
  %c_eval('specrec = PD_clean_notmasked.deflux.omni.specrec;',ic)
  c_eval('specrec = PD_clean.deflux.omni.specrec;',ic)
  specrec.p(specrec.p==0) = NaN;  
  [h_sp,hcb] = irf_spectrogram(hca,specrec,'donotfitcolorbarlabel');
  hca.YScale = 'log'; 
  hcb.YLabel.String = 'DEF keV/(cm^2 s sr keV)';

  hca.YTick = 10.^(0:5);
  hold(hca,'on')
  %irf_plot(hca,tsElow,'color',[0 0 0],'linewidth',3)
  %irf_legend(hca,{'E_{low}'},[0.02 0.5],'color','k','fontweight','bold','fontsize',fontsize)
  %irf_legend(hca,{'E_{low}'},[0.02 0.5],'color','k','fontweight','bold','fontsize',fontsize,'backgroundcolor','w')
  hold(hca,'off')
  %hca.YLabel.String = 'E_{low} (eV)';
  hca.YLabel.String = {'E_i','(eV)'};
  hca.YLabel.Interpreter = 'tex';
  hca.Color = color_nan;  
  hca.XGrid = 'off';
  hca.YGrid = 'off';
end
if 0 % dEFlux ele
  hca = irf_panel('ele dEF omni');
  set(hca,'ColorOrder',mms_colors('xyza'))
  %c_eval('specrec = PD_clean_notmasked.deflux.omni.specrec;',ic)
  %c_eval('specrec = ePD_clean.deflux.omni.specrec;',ic)
  c_eval('specrec = ePDist?.deflux.omni.specrec;',ic)
  specrec.p(specrec.p==0) = NaN;  
  [h_sp,hcb] = irf_spectrogram(hca,specrec,'donotfitcolorbarlabel');
  hca.YScale = 'log'; 
  hcb.YLabel.String = 'DEF keV/(cm^2 s sr keV)';

  hca.YTick = 10.^(0:5);
  hold(hca,'on')
  %irf_plot(hca,tsElow,'color',[0 0 0],'linewidth',3)
  %irf_legend(hca,{'E_{low}'},[0.02 0.5],'color','k','fontweight','bold','fontsize',fontsize)
  %irf_legend(hca,{'E_{low}'},[0.02 0.5],'color','k','fontweight','bold','fontsize',fontsize,'backgroundcolor','w')
  hold(hca,'off')
  %hca.YLabel.String = 'E_{low} (eV)';
  hca.YLabel.String = {'E_e','(eV)'};
  hca.YLabel.Interpreter = 'tex';
  hca.Color = color_nan;  
  hca.XGrid = 'off';
  hca.YGrid = 'off';
end
if 0 % fi red L
  hca = irf_panel('fi L');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fi?_L.specrec;',ic)
  specrec.p(specrec.p==0) = NaN;  
  %specrec.f = specrec.f - v_xline;
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  delete(hcb)
  set(hca,'ColorOrder',mms_colors('xyza'))
  %irf_legend(hca,{'x','y','z'},[0.98,0.3],'fontsize',fontsize);
  
    
  hca.NextPlot = "add";
  %c_eval('irf_plot(hca,mvaVi?.x,''k-'')',ic)
  c_eval('irf_plot(hca,irf.ts_scalar(mvaVi?.time,repmat(vL_xline,[mvaVi?.length,1])),''k--'')',ic)
  hca.NextPlot = "replace";

  hca.YLabel.String = {'v_{iL}','(km/s)'};
  hca.Color = color_nan;

  %irf_legend(hca,sprintf('N_{mean} = %g',nMovMean),[0.02,0.1],'fontsize',fontsize);
  %irf_legend(hca,{sprintf('N_{mean} = %g',nMovMean),' one-counts removed'},[0.02,0.98],'fontsize',fontsize,'color','k');
end
if 0 % fi red M
  hca = irf_panel('fi M');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fi?_M.specrec; ',ic)
  specrec.p(specrec.p==0) = NaN;
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  hcb.YLabel.String = 'PSD s/m^4';
  set(hca,'ColorOrder',mms_colors('xyza'))
  %irf_legend(hca,{'x','y','z'},[0.98,0.3],'fontsize',fontsize);
  
  
  hca.NextPlot = "add";
  %c_eval('irf_plot(hca,mvaVi?.y,''k-'')',ic)
  hca.NextPlot = "replace";
  
  hca.YLabel.String = {'v_{iM}','(km/s)'};
  hca.Color = color_nan;
end
if 0 % fi red N
  hca = irf_panel('fi N');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fi?_N.specrec; ',ic)
  specrec.p(specrec.p==0) = NaN;
  
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  delete(hcb)
  
  set(hca,'ColorOrder',mms_colors('xyza'))
  %irf_legend(hca,{'x','y','z'},[0.98,0.3],'fontsize',fontsize);
  
  
  hca.NextPlot = "add";
  %c_eval('irf_plot(hca,mvaVi?.z,''k-'')',ic)
  hca.NextPlot = "replace";

  hca.YLabel.String = {'v_{iN}','(km/s)'};
  hca.Color = color_nan;
end
if 0 % fe red L
  hca = irf_panel('fe L');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fe?_L.specrec(''1D_velocity'',''10^3 km/s''); ',ic)
  specrec.p(specrec.p==0) = NaN;
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  hcb.YLabel.String = 'PSD s/m^4';
  set(hca,'ColorOrder',mms_colors('xyza'))   
  hca.YLabel.String = {'v_{e,x}','(km/s)'};
  hca.Color = color_nan;
  hca.YLim = 40*[-1 1]-10;
  hca.CLim = [-5 -2.7];
  hca.YGrid = "on";
  hca.Layer = "top";
end
if 0 % fe red N
  hca = irf_panel('fe N');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fe?_N.specrec(''1D_velocity'',''10^3 km/s''); ',ic)
  specrec.p(specrec.p==0) = NaN;
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  hcb.YLabel.String = 'PSD s/m^4';
  set(hca,'ColorOrder',mms_colors('xyza'))   
  hca.YLabel.String = {'v_{e,z}','(km/s)'};
  hca.Color = color_nan;
  hca.YLim = 40*[-1 1]-10;
  hca.CLim = [-5 -2.7];
  hca.YGrid = "on";
  hca.Layer = "top";
end
if 0 % fe red N vint
  hca = irf_panel('fe N vint');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fe?_N_vint.specrec(''1D_velocity'',''10^3 km/s''); ',ic)
  specrec.p(specrec.p==0) = NaN;
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  hcb.YLabel.String = 'PSD s/m^4';
  set(hca,'ColorOrder',mms_colors('xyza'))   
  hca.YLabel.String = {'v_{e,z}','(km/s)'};
  hca.Color = color_nan;
  hca.YLim = 40*[-1 1]-10;
  hca.CLim = [-5 -2.7];
  hca.YGrid = "on";
  hca.Layer = "top";
end
if 1 % fe red M
  hca = irf_panel('fe M');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fe?_M.specrec(''1D_velocity'',''10^3 km/s''); ',ic)
  specrec.p(specrec.p==0) = NaN;
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  hcb.YLabel.String = 'PSD s/m^4';
  set(hca,'ColorOrder',mms_colors('xyza'))   
  hca.YLabel.String = {'v_{e,y}','(10^3 km/s)'};
  hca.Color = color_nan;
  hca.YLim = 40*[-1 1]-10;
  hca.CLim = [-5 -2.7];
  hca.YGrid = "on";
  hca.Layer = "top";
  hca.GridAlpha = 0.5;
  hca.GridLineWidth = 1;

  if 1 % add slippage
    ax_e1 = axes('position',hca.Position);
    ax_e1.YAxisLocation = "right";
    ax_e1.YLim = (hca.YLim*1e6)*units.me/units.e*1e3;
    ax_e1.Color = "none";
    ax_e1.YLabel.String = '(m_e/e)v_{e,y} (mWb/m)';
    ax_e1.XTick = [];
    ax_e1.TickDir = "out";

    %hcb.Location = "south";
    %hcb.Position(1) = 1.2;
    %hcb.Label.BackgroundColor = 'w';
    hcb.Position(1) = 0.89;
    %hca.GridAlpha = 0.5;
    hca.TickDir = "in";
    %ax_e1.YLabel.FontSize = fontsize;
    ax_e1.FontSize = fontsize;
  end
end
if 0 % fe red M, vint
  hca = irf_panel('fe M vint');
  set(hca,'ColorOrder',mms_colors('xyza'))
  c_eval('specrec = fe?_M_vint.movmean(1).specrec(''1D_velocity'',''10^3 km/s''); ',ic)
  specrec.p(specrec.p==0) = NaN;
  c_eval('[~,hcb] = irf_spectrogram(hca,specrec,''donotfitcolorbarlabel'');',ic)   
  hcb.YLabel.String = 'PSD s/m^4';
  set(hca,'ColorOrder',mms_colors('xyza'))   
  hca.YLabel.String = {'v_{e,y}','(10^3 km/s)'};
  hca.Color = color_nan;
  hca.YLim = 40*[-1 1]-10;
  hca.CLim = [-5 -2.7];
  hca.YGrid = "on";
  hca.Layer = "top";
  hca.GridAlpha = 0.5;
  hca.GridLineWidth = 1;

  if 1 % add slippage
    ax_e = axes('position',hca.Position);
    ax_e.YAxisLocation = "right";
    ax_e.YLim = (hca.YLim*1e6)*units.me/units.e*1e3;
    ax_e.Color = "none";
    ax_e.YLabel.String = '(m_e/e)v_{e,y} (mWb/m)';
    ax_e.XTick = [];
    ax_e.TickDir = "out";

    %hcb.Location = "south";
    %hcb.Position(1) = 1.2;
    %hcb.Label.BackgroundColor = 'w';
    hcb.Position(1) = 0.86;
    %hca.GridAlpha = 0.5;
    hca.TickDir = "in";
  end
end

if 0 % electron density
  hca = irf_panel('ne');
  set(hca,'ColorOrder',mms_colors('123'))  
  c_eval('irf_plot(hca,{ne?,n_red_,n_red_vint},''comp'');',ic)
  hca.YLabel.String = {'n_e','(cm^{-3})'};
  set(hca,'ColorOrder',mms_colors('123'))
  irf_legend(hca,{'fpi','red','red vint'},[0.98 0.98],'fontsize',fontsize);
end 
irf_plot_axis_align
%irf_zoom(h,'x',tint_figure)
%irf_zoom(h,'x',tint_figure_zoom)
%irf_zoom(h,'x',tint_figure_zoom_incl_sep)
irf_zoom(h,'x',time_xline + 5*[-1 1])
irf_zoom(h(1),'y')

hl = findobj(gcf,'type','line'); c_eval('hl(?).LineWidth = 1.;',1:numel(hl))
c_eval('h(?).LineWidth = 1.;',1:numel(h))

%irf_zoom(h(1:4),'y')
%irf_pl_mark(h,time_xline+0,'black','linestyle','-.')
%irf_pl_mark(h,time_xline_ion,'red','linestyle',':')
irf_plot_axis_align
h(end).XTickLabelRotation = 0;
c_eval('h(?).YLabel.Interpreter = ''tex'';',1:numel(h))
%h(1).Title.String = sprintf('N_{movmean} = %g',nMovMean);
c_eval('h(?).FontSize = fontsize;',1:numel(h))

c_eval('h(?).XGrid = ''off''; h(?).YGrid = ''off'';',1:3)

%hlinks = linkprop(h(1+[5 6 7]),{'CLim'});
%h(1+6).CLim = [-4   -1];
colormap(pic_colors('candy6'))
colormap(irf_colormap('magma'))
%h(1+4).CLim = [ 3   6.0];

% Add length on top
if 0
  %ax2 = axes('position',h(1).position);
  %delete(ax2)
  ax2 = axes('Position',h(1).Position,'XAxisLocation','top','YAxisLocation','right','color','none','TickDir','out');
  userdata = get(gcf,'userdata');
  %
  di = mean(di3.tlim(time_xline+5*[-1 1]).data,1);
  tstart = irf_time(userdata.t_start_epoch,'epoch>EpochTT');
  dt = time_xline - tint_figure_zoom_incl_sep(1);
  dt = time_xline - tstart;
%dt = 0;



  xlim_s = h(1).XLim-1*dt; % time
  
  xlim_km = xlim_s*170;
  xlim_di = xlim_km/di;
  
  %xdata = (xlim_km(1):1000:xlim_km(end))/170;
  %xdata = (-10000:1000:10000)/170;
  
  xdata_di = -100:1:100;
  
  ax2.XTick = xdata_di+0*dt/di;

  ax2.XLim = xlim_di+0*dt/di;

  ax2.XLabel.String = 'd_i';
  ax2.XAxisLocation = 'top';
  ax2.YAxisLocation = 'right';
  ax2.YTick = [];
  ax2.XTickLabelRotation = 0;
  ax2.FontSize = fontsize;

%%
end

if exist('ax_e1','var'), ax_e1.XTick = []; ax_e1.XLabel = []; end
%if exist('ax_e','var'), ax_e.XTick = []; ax_e.XLabel = []; end

legends = {'a)','b)','c)','d)','e)','f)','g)','h)','i)','j)','k)','l)','m)'};
nInd = 1;
for ii = 1:numel(h)
  %irf_legend(h(ii),legends{nInd},[0.01 0.98],'color',[0 0 0],'fontsize',fontsize+1)
  irf_legend(h(ii),legends{nInd},[-0.15 0.999],'color',[0 0 0],'fontsize',fontsize+1)
  nInd = nInd + 1;
  h(ii).FontSize = fontsize;
  h(ii).YLabel.Position(1) = -0.08;
  %h(ii).Position(1) = h(ii).Position(1)-0.05;
end


%irf_legend(0,{sprintf('L=[%.2f,%.2f,%.2f], M = [%.2f,%.2f,%.2f], N = [%.2f,%.2f,%.2f]',L(1),L(2),L(3),M(1),M(2),M(3),N(1),N(2),N(3)),sprintf('nMean=[%g,%g,%g,%g], nThresh = %g',nMean(1),nMean(2),nMean(3),nMean(4),nThresh)}',[0.05 0.01],'fontsize',fontsize-5)

%% VDFs and magnetic topology
PDe = ePDist3.elim([100 Inf]).movmean(3);
%PDe = ePDist3.elim([100 Inf]);
tint_vdf = time_xline + 1*[-1 1];
time_vdf = time_xline +-0;
[~,it] = min(abs(PD.time-time_vdf));
it = it -0;
[~,it_e] = min(abs(PDe.time-time_vdf));
it = it -0;
pd = PD(it);
pde = PDe(it_e);
Mdsl = tsMdsl3.resample(pd);
Ldsl = tsLdsl3.resample(pd);
Ndsl = tsNdsl3.resample(pd);

units = irf_units;
Lz  = 1000e3;          % m, half-thickness (z)
Lx  = 10*Lz;          % m, half-length (x), aspect ratio 10
Bx0 = 10e-9;           % T, reconnecting field at |z| = Lz
Bz0 = Bx0*Lz/Lx;      % T, = Bx0/10, field at |x| = Lx

A0 = @(x,z) -Bx0*z.^2/(2*Lz) + Bz0*x.^2/(2*Lx);   % T*m
A = @(x,z) A0(x,z);
Bx = @(x,z) -Bx0*z/Lz;      % = -dA/dz
Bz = @(x,z)  Bz0*x/Lx;      % =  dA/dx

xemax = 2*Lx/10;
zemax = 2*Lx/10/10;
ximax = 2*Lx/01;
zimax = 2*Lx/01/10;

vref_ion = [-500 500];
vref_ele = [-30e3 -20e3 -10e3]*1;
colors = mms_colors('matlab');

nrows = 2; ncols = 3;
t = tiledlayout(nrows,ncols);
%t = tiledlayout(2,3);
isub = 1;
h(isub) = nexttile([1,1]); isub = isub + 1; 
h(isub) = nexttile([1,2]); isub = isub + 1;
h(isub) = nexttile([1,1]); isub = isub + 1;
h(isub) = nexttile([1,2]); isub = isub + 1;
isub = 1;

if 1 % ion vdf
  %hca = nexttile([1 1]); 
  hca = h(isub); isub = isub + 1;
  vdf = pd.reduce('2D',Mdsl,Ndsl,'vg',-2000:50:2000);
  
  vscale = 1e0;    
  vint1 = [0 inf];
  vint2 = [-inf 0];
  v_center = vdf.depend{1}(1,:);
  dv = v_center(2)-v_center(1);
  
  vidx1 = find(all([v_center>vint1(1); v_center<vint1(2)]',2));
  data1 = mean(vdf.data,1);
  data1 = data1(:,:,vidx1);
  data1 = sum(data1,3)*dv*1e3;
  
  vidx2 = find(all([v_center>vint2(1); v_center<vint2(2)]',2));
  data2 = mean(vdf.data,1);
  data2 = data2(:,:,vidx2);
  data2 = sum(data2,3)*dv*1e3;
      
  colors_line = [0 0 0; 0.7 0.7 0.7];
  plot(hca,v_center/vscale,[data1],'LineWidth',1,'Color',colors_line(1,:))
  hold(hca,'on')
  plot(hca,v_center/vscale,[data2],'LineWidth',1,'Color',colors_line(2,:))  
  hold(hca,'off')
  hca.XLabel.String = 'v_{i,y} (km/s)';
  hca.XLim = 2000*0.95*[-1 1];
  hca.XTick = -2000:1000:2000;
  hca.YLabel.String = 'f_i (s/m^4)';
  hca.ColorOrder = [0 0 0; 0.6 0.6 0.6];
  irf_legend(hca,{'v_z>0','v_z<0'}',[0.98 0.98])

  hold(hca,'on')
  for i = 1:numel(vref_ion)    
    plot(hca,vref_ion(i)*[1 1],hca.YLim,'color',colors(i,:),'linestyle','--','linewidth',1)  
  end
  hold(hca,'off')

  ax = axes('position',hca.Position);
  ax.YAxisLocation = "origin";
  ax.XLim = (hca.XLim*1e3)*units.mp/q*1e3;
  ax.Color = "none";
  ax.XLabel.String = '-(m_p/e)\Delta{v_y} (mWb/m)';
  ax.YTick = [];
  ax.XAxisLocation = "top";
  hlinks_i = linkprop([hca ax],'Position');
end
if 1 % B topology and ion slippage
  hca = h(isub); isub = isub + 1;
  [X,Z] = ndgrid(ximax*linspace(-1,1,101),zimax*linspace(-1,1,100));
  minA = floor(min([A(X(:),Z(:))])*1e3)*1e-3;
  maxA =  ceil(max([A(X(:),Z(:))])*1e3)*1e-3;    
  levA = minA:5e-3:maxA;
  levA = levA-min(abs(levA));

  contour(hca,X*1e-3,Z*1e-3,A(X,Z)*1e3,levA*1e3,"ShowText",showText,'color','k')
  hca.XLabel.String = 'x (km)';
  hca.YLabel.String = 'z (km)';
  hca.Title.String = 'A_y (mWb/m)';
  hca.CLim = [minA maxA]*1e3;
  hold(hca,'on')
  contour(hca,X*1e-3,Z*1e-3,A(X,Z)*1e3,[0 0],"ShowText",showText,'color','k','linestyle','--')
  hold(hca,'off')

  hold(hca,'on')  
  plot(hca,1e-3*xemax*[-1 1 1 -1 -1],1e-3*zemax*[-1 -1 1 1 -1],'color','k','linestyle',':','linewidth',1)    
  hold(hca,'off')

  hold(hca,'on')
  for i = 1:numel(vref_ion)    
    Aref = (vref_ion(i)*1e3)*units.mp/q*1e3;
    contour(hca,X*1e-3,Z*1e-3,A(X,Z)*1e3,Aref*[1 1],"ShowText",false,'color',colors(i,:),'linestyle','--','linewidth',2)
  end
  hold(hca,'off')
  hca.XAxis.Exponent = 0;
end
if 1 % electron vdf
  hca = h(isub); isub = isub + 1;
  vdf = pde.reduce('1D',Mdsl,'vg',-40000:500:40000,'vint',10e3*[0 1]);
  plot(hca,vdf.depend{1},vdf.data*1e3,'k','linewidth',1)
  hca.XLim = 50000*0.95*[-1 0.2];

  ax_e = axes('position',hca.Position);
  ax_e.YAxisLocation = "origin";
  ax_e.XLim = (hca.XLim*1e3)*units.me/q*1e3;
  ax_e.Color = "none";
  ax_e.XLabel.String = '-(m_e/e)\Delta{v_y} (mWb/m)';
  ax_e.YTick = [];
  ax_e.XAxisLocation = "top";

  hlinks_e = linkprop([hca ax_e],'Position');

  hca.XLabel.String = 'v_{e,y} (km/s)';
  hca.YLabel.String = 'f_e (10^{-3} s/m^4)';

  hold(hca,'on')
  for i = 1:numel(vref_ele)    
    plot(hca,vref_ele(i)*[1 1],hca.YLim,'color',colors(i,:),'linestyle','--','linewidth',1)  
  end
  hold(hca,'off')
  
  hca.XAxis.Exponent = 0;
  hca.YAxis.Exponent = 0;
  %secLabel = hca.YRuler.SecondaryLabel;
  %secLabel.HorizontalAlignment = 'right';
  
  %secLabel.Position = [0.1 1.02 0];
end
if 1 % B topology and electron slippage
  hca = h(isub); isub = isub + 1;
  %levA = minA(X(:),Z(:))])A:2e-3:maxA;
  Amap = A(X,Z);
  [X,Z] = ndgrid(xemax*linspace(-1,1,101),zemax*linspace(-1,1,100));
  minA = min(Amap(:));
  maxA = max(Amap(:));
  minA = floor(min([A(X(:),Z(:))])*1e3)*1e-3;
  maxA =  ceil(max([A(X(:),Z(:))])*1e3)*1e-3;    
  levA = minA:0.1e-3:maxA;

  contour(hca,X*1e-3,Z*1e-3,A(X,Z)*1e3,levA*1e3,"ShowText",showText,'color','k')
  hca.XLabel.String = 'x (km)';
  hca.YLabel.String = 'z (km)';
  hca.Title.String = 'A_y (mWb/m)';
  hca.CLim = [minA maxA]*1e3;
  hold(hca,'on')
  contour(hca,X*1e-3,Z*1e-3,A(X,Z)*1e3,[0 0],"ShowText",showText,'color','k','linestyle','--')
  hold(hca,'off')

  hold(hca,'on')
  for i = 1:numel(vref_ele)    
    Aref = -(vref_ele(i)*1e3)*units.me/q*1e3;
    contour(hca,X*1e-3,Z*1e-3,A(X,Z)*1e3,Aref*[1 1],"ShowText",false,'color',colors(i,:),'linestyle','--','linewidth',2)
    
  end
  %contour(hca,X*1e-3,Z*1e-3,A(X,Z)*1e3,0*[1 1],"ShowText",false,'color',colors(i,:)*0,'linestyle','--','linewidth',2)
  hold(hca,'off')
  
end

hl = findobj(gcf,'type','line'); c_eval('hl(?).LineWidth = 1.;',1:numel(hl))
c_eval('h(?).LineWidth = 1.;',1:numel(h))

irf_legend(h(1),'a)',[-0.2 1.1],'color',[0 0 0],'fontsize',fontsize+1)
irf_legend(h(2),'b)',[-0.1 1.1],'color',[0 0 0],'fontsize',fontsize+1)
irf_legend(h(3),'c)',[-0.2 1.1],'color',[0 0 0],'fontsize',fontsize+1)
irf_legend(h(4),'d)',[-0.1 1.1],'color',[0 0 0],'fontsize',fontsize+1)

delete(hc1)
delete(hc2)
hc1 = connect_axes(h(2), [-xemax zemax]*1e-3, h(4), [-xemax zemax]*1e-3, 'Color','k', 'LineStyle','--');
hc2 = connect_axes(h(2), [xemax zemax]*1e-3, h(4), [xemax zemax]*1e-3, 'Color','k', 'LineStyle','--');
%hc1 = connect_axes(h(2), [xemax -zemax]*1e-3, h(4), [xemax -zemax]*1e-3, 'Color','k', 'LineStyle','--');

%legends = {'a)','b)','c)','d)','e)','f)','g)','h)','i)','j)','k)','l)','m)'};
%nInd = 1;
%for ii = 1:numel(h)
%  %irf_legend(h(ii),legends{nInd},[0.01 0.98],'color',[0 0 0],'fontsize',fontsize+1)
%  irf_legend(h(ii),legends{nInd},[-0.2 1.1],'color',[0 0 0],'fontsize',fontsize+1)
%  nInd = nInd + 1;
%  %h(ii).FontSize = fontsize;
%  %h(ii).YLabel.Position(1) = -0.08;
%  %h(ii).Position(1) = h(ii).Position(1)-0.05;
%end

%% Magnetic field model, SI units, 2D
units = irf_units;
Lz = 700e3; % m
Lx = Lz*20;

A0 = @(x,z,B0) -B0*(z/Lz).^2 + B0*(x/Lx).^2;
A0 = @(x,z,B0) +Lz*B0*abs(z/Lz).^2 - Lx*B0*abs(x/Lx).^2;
%A0 = @(x,z,B0) -B0*Lz.*log(cosh(z/Lz)) + Lx*B0*abs(x).^1/Lx;

A = @(x,z,t,B0,E0) A0(x,z,B0) - E0*t;
Bx = @(x,z,t,B0,E0) -gradient(A(x,z,t,B0,E0),z);
Bz = @(x,z,t,B0,E0) gradient(A(x,z,t,B0,E0),x);

z = (4*Lz)*linspace(-1,1,4000);
x = (8*Lz)*linspace(-1,1,4001);

[X,Z] = ndgrid(x,z);


B0 = 5e-9;
E0 = 3e-3;
t1 = 0;
t2 = 0.8; % s
m = units.mp;
q = units.e;
minA = (min([A(X(:),Z(:),t1,B0,E0);A(X(:),Z(:),t2,B0,E0)])); % Wb
maxA = (max([A(X(:),Z(:),t1,B0,E0);A(X(:),Z(:),t2,B0,E0)]));
levA = linspace(minA,maxA,15);
showText = "off";
if 1
minA = floor(min([A(X(:),Z(:),t1,B0,E0);A(X(:),Z(:),t2,B0,E0)])*1e3)*1e-3;
maxA =  ceil(max([A(X(:),Z(:),t1,B0,E0);A(X(:),Z(:),t2,B0,E0)])*1e3)*1e-3;
levA = linspace(minA,maxA,(maxA-minA)*1e3+1);
levA = minA:1e-3:maxA;
showText = "on";
end
traceA = (maxA+minA)/2;
traceA = -3*1e-3;

h = setup_subplots(2,2); 
isub = 1;

hca = h(isub); isub = isub + 1;
%plot(hca,z,B(z,t1,B0,E0),z,B(z,t2,B0,E0))
plot(hca,z*1e-3,Bx(0,z,t1,B0,E0)*1e9)
hca.YLim = hca.YLim*1.2;
hca.XLabel.String = 'z (km)';
hca.YLabel.String = 'B_x (nT)';
%irf_legend(hca,{"B_x = " + ''},[0.02 0.98])
hca.XLim = z([1 end])*1e-3;

hca = h(isub); isub = isub + 1;
plot(hca,z*1e-3,A(0,z,t1,B0,E0)*1e3,z*1e-3,A(0,z,t2,B0,E0)*1e3)
if 1
hold(hca,'on')
[~,iz] = min(abs(A(0,z,t1,B0,E0)-traceA)); plot(hca,z(iz)*1e-3,A(0,z(iz),t1,B0,E0)*1e3,'k.'); iz1 = iz;
[~,iz] = min(abs(A(0,z,t2,B0,E0)-traceA)); plot(hca,z(iz)*1e-3,A(0,z(iz),t2,B0,E0)*1e3,'k.'); iz2 = iz;

%q = quiver(hca,z(iz1)*1e-3,traceA,(z(iz2)-z(iz1))*1e-3,0,0);
%q.LineWidth = 0.5;
%q.MaxHeadSize = 1;
%q.Color = 'k';
hold(hca,'off')
end
hca.XLabel.String = 'z (km)';
hca.YLabel.String = 'A_y (mWb)';
hca.Title.String = {"A_y = A_y(z,t=0)-E_0t"};
%irf_legend(hca,{'A_y(t_1)','A_y(t_2)'}',[0.98 0.98])
%irf_legend(hca,{"A_y = A_y(z,t=0)-E_0t"},[0.02 0.02],'color','k')
hca.XLim = z([1 end])*1e-3;
ax_e = axes('position',hca.Position);
ax_e.YAxisLocation = "right";
ax_e.YLim = hca.YLim*q/m*1e-3*1e-3;
ax_e.Color = "none";
ax_e.YLabel.String = '-(m_p/e)\Delta{v_y} (km/s)';
ax_e.XTick = [];
%yyaxis(hca,'right')
%ylim(ylim(gca)*units.e/units.mp)
%ylabel('Scaled quantity')

hca = h(isub); isub = isub + 1;
contourf(hca,X*1e-3,Z*1e-3,A(X,Z,t1,B0,E0)*1e3,levA*1e3,"ShowText",showText)
hca.XLabel.String = 'x';
hca.YLabel.String = 'z';
hca.Title.String = 'A_y(t_1)';
hca.CLim = [minA maxA]*1e3;

hca = h(isub); isub = isub + 1;
contourf(hca,X*1e-3,Z*1e-3,A(X,Z,t2,B0,E0)*1e3,levA*1e3,"ShowText",showText)
hca.Title.String = 'A_y(t_2)';
hca.CLim = [minA maxA]*1e3;

hlinks = linkprop(h([4 3]),{'CLim'});

colormap(flipdim(irf_colormap(gca,"Blues"),1))
%colormap(irf_colormap(gca,"Magma"))
colormap(flipdim(irf_colormap(gca,"spectral"),1))

%%
t = tiledlayout(2,3);
hca(1) = nexttile([1,2]);
hca(2) = nexttile([1,1]);
hca(3) = nexttile([1,2]);
hca(4) = nexttile([1,1]);
%hca = nexttile(1,2:3);
%hca = nexttile(1);