function MS_REM_sample_figure(ii, ms, pre_raw, post_raw, pre_filt,post_filt, pre_binary, post_binary, pre_denoise, post_denoise, pre_deconv, post_deconv)



hold on
h1 = plot(pre_raw(:,ii), 'k');
h2 = plot(pre_filt(:,ii), 'm');

h3 = plot(pre_binary(:,ii)/10, 'r');
h4 = plot(pre_denoise(:,ii), 'b');
h5 = plot(pre_deconv(:,ii)*10, 'c');


plot((1:length(ms.RawTraces(:,ii)))+length(pre_raw),ms.RawTraces(:,ii), 'k')
plot((1:length(ms.RawTraces(:,ii)))+length(pre_raw),ms.FiltTraces(:,ii), 'm')

plot((1:length(ms.RawTraces(:,ii)))+length(pre_raw),ms.Binary(:,ii)/10, 'r')
plot((1:length(ms.RawTraces(:,ii)))+length(pre_raw),ms.denoise(:,ii), 'b')
plot((1:length(ms.RawTraces(:,ii)))+length(pre_raw),ms.deconv(:,ii)*10, 'c')

vec = (1:length(post_raw(:,ii)))+length(pre_raw)+length(ms.Binary(:,ii));

plot(vec,post_raw(:,ii), 'k')
plot(vec,post_filt(:,ii), 'm')

plot(vec,post_binary(:,ii)/10, 'r')
plot(vec,post_denoise(:,ii), 'b')
plot(vec,post_deconv(:,ii)*10, 'c')


vline(length(pre_raw))
vline(length(pre_raw)+length(ms.Binary(:,ii)))
legend([h1 h2 h3 h4 h5], 'Raw','Filt', 'Binary', 'Denoised', 'Deconvolved')
