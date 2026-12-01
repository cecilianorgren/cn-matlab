
omnidata = irf_get_data(tint.epochUnix+24*60*60*[-1 1]','AE','omni_min');
tsAe = irf.ts_scalar(irf_time(omnidata(:,1),'epoch>EpochTT'),omnidata(:,2));

%%
h = irf_plot(3);
hca = irf_panel('AE');
irf_plot(hca,tsAe)
irf_zoom(hca,'x',tsAe.time)
hca.XLabel = [];
hca.YLabel.String = 'AE index';

hca = irf_panel('delme');
delete(hca);

if 1
hca = irf_panel('v');
irf_plot(hca,{gseVe3.x.resample(gseVi3),gseVi3.x},'comp')
irf_zoom(hca,'x',gseVi3.time)
hca.Position(2) = hca.Position(2) + 0.20;
hca.YLabel.String = 'v_x (km/s)';
hca.YLabel.Interpreter = 'tex';
irf_legend(hca,{'v_e','v_i'},[0.98 0.98])
hca.YLim = [-9000 9000];
end
if 0
  hca = irf_panel('v');
  irf_plot(hca,gseVi3)
  irf_zoom(hca,'x',gseVi3.time)
  hca.Position(2) = hca.Position(2) + 0.20;
  hca.YLabel.String = 'v_i (km/s)';
  hca.YLabel.Interpreter = 'tex';
end

irf_plot_zoomin_lines_between_panels(h(1),h(3))