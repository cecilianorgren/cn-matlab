%% 

SDP_preamp_noise
%% Plot different noises
t = tiledlayout(1,1);
hca = nexttile;
hca.NextPlot = "add";

loglog(hca,SDP_thermal_noise_bias(:,1),SDP_thermal_noise_bias(:,2));
loglog(hca,SDP_thermal_noise_bias_2(:,1),SDP_thermal_noise_bias_2(:,2));
loglog(hca,SDP_shot_noise_photoelectron_bias(:,1),SDP_shot_noise_photoelectron_bias(:,2));
loglog(hca,SDP_instr_noise(:,1),SDP_instr_noise(:,2)*1);

loglog(hca,SDP_EMC.f,SDP_EMC.Epower,'--*')

loglog(hca,SW_example_Espectra_Cluster4(:,1),SW_example_Espectra_Cluster4(:,2))

hca.XLabel.String = 'f (Hz)';
hca.YLabel.String = 'S_E ((mV/m)^2/Hz)';
hca.XScale = 'log';
hca.YScale = 'log';
hca.XLim =f([1 end]);
hca.Box = 'on';
irf_legend(hca,{'thermal noise bias ~1/f','thermal noise bias ~1/f^2','shot noise photoelectron bias','preamp noise','SDP EMC'}',[0.98 0.98])

hca.NextPlot = "replaceall";