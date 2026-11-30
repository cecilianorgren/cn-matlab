%A = tsB;
%B = tsE.resample(A);


ic = 1;

A1 = A1_180;
A2 = A1_000;

c_eval('intEdt? = irf_integrate(gseE?par);',ic);  
flow = 50;
c_eval('B? = gseE?par.filt(flow,0,[],5);',ic)
c_eval('B?_int = intEdt?.filt(flow,0,[],5);',ic)

%B = gseE1par.filt(10,0).integrate.resample(A1);
B = B1_int.resample(A1);
%%
A = A2;
x = A.data;
y = B.data;
fs = 1/(A.time(2)-A.time(1));

[wcoh, wcs, f, coi] = wcoherence(x, y, fs);   % Wavelet Toolbox
t = (0:numel(x)-1)/fs;

figure
pcolor(t, f, wcoh); shading flat
set(gca,'YScale','log'); hold on
plot(t, coi, 'w--', 'LineWidth', 1.5)        % cone of influence
colorbar; clim([0 1])
xlabel('Time (s)'); ylabel('Frequency (Hz)')

%%
tsWc2 = TSpectra(A.time,{wcoh'},f,'f');

h = irf_plot(5);
hca = irf_panel('B');
irf_plot(hca,B)

hca = irf_panel('A1');
irf_plot(hca,A1)

hca = irf_panel('A2');
irf_plot(hca,A2)

hca = irf_panel('B A1');
irf_spectrogram(hca,tsWc.flim([flow Inf]).specrec,'lin')

hca = irf_panel('B A2');
irf_spectrogram(hca,tsWc2.flim([flow Inf]).specrec,'lin')

%%
nwin  = 1024/4;  nover = round(0.875*nwin);  nfft = 2*nwin;
[X,f,t] = spectrogram(x, hann(nwin), nover, nfft, fs);
[Y,~,~] = spectrogram(y, hann(nwin), nover, nfft, fs);

Sxy = X .* conj(Y);
Sxx = abs(X).^2;
Syy = abs(Y).^2;

% smooth along time (and optionally frequency)
K  = 9;                                  % number of time bins to average
ker = ones(1,K)/K;
Sxy_s = conv2(Sxy, ker, 'same');
Sxx_s = conv2(Sxx, ker, 'same');
Syy_s = conv2(Syy, ker, 'same');

coh   = abs(Sxy_s).^2 ./ (Sxx_s .* Syy_s);
phase = angle(Sxy_s);                    % phase of x relative to y (rad)

h = setup_subplots(4,1);
isub = 1;

hca = h(isub); isub = isub + 1;
tpl = (real(X));
pcolor(hca,t, f, tpl); 
shading(hca,'flat')
set(hca,'YScale','log'); 

hca = h(isub); isub = isub + 1;
pcolor(hca,t, f, imag(X)); 
shading(hca,'flat')
set(hca,'YScale','log'); 


hca = h(isub); isub = isub + 1;
pcolor(hca,t, f, real(Y)); 
shading(hca,'flat')
set(hca,'YScale','log'); 

hca = h(isub); isub = isub + 1;
pcolor(hca,t, f, (imag(Y))); 
shading(hca,'flat')
set(hca,'YScale','log'); 
