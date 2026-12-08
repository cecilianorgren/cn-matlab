%% 

SDP_preamp_noise
%% Plot different noises
shortening = (1/1)^2;
t = tiledlayout(1,1);
hca = nexttile;
hca.NextPlot = "add";
legs = {};
loglog(hca,SDP_thermal_noise_bias(:,1),SDP_thermal_noise_bias(:,2)); legs{end+1} = 'thermal noise photoelectrons ~1/f';
%loglog(hca,SDP_thermal_noise_bias_2(:,1),SDP_thermal_noise_bias_2(:,2)*shortening); legs{end+1} = 'thermal noise photoelectrons, ~1/f^2';
loglog(hca,SDP_shot_noise_photoelectron_bias(:,1),SDP_shot_noise_photoelectron_bias(:,2)*shortening); legs{end+1} = 'shot noise photoelectrons';
loglog(hca,SDP_instr_noise(:,1),SDP_instr_noise(:,2)*1); legs{end+1} = 'instrument noise';

loglog(hca,SDP_EMC.f,SDP_EMC.Epower,'--*'); legs{end+1} = "EFI-SDP Req.'s";

%loglog(hca,SP.f,SP.Epower,'--*')

loglog(hca,SW_example_Espectra_Cluster4(:,1),SW_example_Espectra_Cluster4(:,2)); legs{end+1} = 'Cluster SW';
%loglog(SW_example_Espectra_MMS4brstShock(:,1), SW_example_Espectra_MMS4brstShock(:,2)); legs{end+1} = 'MMS brst Shock';
loglog(MP_example_Espectra_MMS1brstMPwhi(:,1), MP_example_Espectra_MMS1brstMPwhi(:,2)); legs{end+1} = 'MMS brst MP whistler';
loglog(SW_example_Espectra_MMS4hmfe(2048:end,1), SW_example_Espectra_MMS4hmfe(2048:end,2)); legs{end+1} = 'MMS hmfe SW LW';

hca.XLabel.String = 'f (Hz)';
hca.YLabel.String = 'S_E ((mV/m)^2/Hz)';
hca.XScale = 'log';
hca.YScale = 'log';
hca.XLim =f([1 end]);
hca.Box = 'on';
irf_legend(hca,legs',[0.98 0.98])

hca.NextPlot = "replaceall";