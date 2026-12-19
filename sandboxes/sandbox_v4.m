%% Master_JK_TFC



%% process a session

ms_dir = 'W:\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22' ; 
csc_dir = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\JKA_HPC_05\customEntValHere\JKA_05_07_2025_04_22_TFC1'; 
% csc_dir = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\JKA_HPC_05\customEntValHere\JKA_05_07_2025_04_22_TFC1'; 
HD_pre = 'W:\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22\10_11_58\My_V4_Miniscope'; 
HD_wake = 'W:\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22\12_45_28\My_V4_Miniscope'; 
HD_post = 'W:\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22\13_22_30\My_V4_Miniscope';
% get the NLX
cd(csc_dir)
evts = MS_LoadEvents(); 
if length(evts.t{1}) ==3
    pre_evts = restrict(evts, evts.t{1}(1), evts.t{2}(1));
    wake_evts = restrict(evts, evts.t{1}(2), evts.t{2}(2));

    post_evts = restrict(evts, evts.t{1}(3), evts.t{2}(3));
else
    pre_evts = restrict(evts, evts.t{1}(1), evts.t{2}(1));
    post_evts = restrict(evts, evts.t{1}(2), evts.t{2}(2));

end


cfg_csc.desired_sampling_frequency = 2000; 
csc = MS_LoadCSC(cfg_csc);

% filter the signal into theta and delta


% get the miniscope

load([ms_dir filesep 'ms.mat']); 


parts = strsplit(csc_dir, '\'); 
% parts = strsplit(parts{end}, '_');
info.subject = parts{end}(1:3); 
info.session = parts{end}(end-3:end);
info.date = parts{end};
info.exp = parts{3}; 
info.ms_dir = ms_dir; 
info.csc_dir = csc_dir; 

pre.t0 = ms.tvecs{1}(1); % get the time prime
pre.time = ms.tvecs{1} - ms.tvecs{1}(1);  
% split
pre.t0 = ms.tvecs{1}(1); % get the time prime
pre.time = ms.tvecs{1} - ms.tvecs{1}(1);  
pre.tvec = pre.time; 
pre.time = pre.time*1000; % convert back to ms
pre.Binary = ms.Binary(1:ms.timestamps(1)+1,:); 
pre.RawTraces = ms.RawTraces(1:ms.timestamps(1)+1,:); 
% pre.detrendRaw = ms.detrendRaw(1:ms.timestamps(1)+1,:); 
pre.FiltTraces = ms.FiltTraces(1:ms.timestamps(1)+1,:); 
pre.deconv = ms.deconv(1:ms.timestamps(1)+1,:); 
pre.denoise = ms.denoise(1:ms.timestamps(1)+1,:); 
pre.HD = MS_Load_v4HD(HD_pre);
pre.HD.tvec = pre.HD.tvec - pre.HD.tvec(1); 
pre.nlx_ttl = sort([pre_evts.t{3} pre_evts.t{4}]); 
pre.nlx_t0 = pre.nlx_ttl(1); 
pre.csc = restrict(csc, pre.nlx_ttl(1),pre.nlx_ttl(end));
pre.csc.t0 = pre.csc.tvec(1); 
pre.nlx_ttl = pre.nlx_ttl - pre.nlx_t0; 
pre.csc.tvec = pre.csc.tvec - pre.csc.t0;
pre.csc = restrict(pre.csc, pre.tvec(1), pre.tvec(end)); 

% get hypno for pre
mov_interp = interp1(pre.HD.tvec,pre.HD.data(4,:), pre.csc.tvec);
mov_csc = pre.csc;
mov_csc.data = mov_interp'; 
mov_csc.label = {'move'}; 
mov_csc.cfg.hdr = mov_csc.cfg.hdr{1}; 
[pre.hypno, ~, pre.mov] = MS_get_hypno_v4(MS_select_tsd(pre.csc, {'CSC1.ncs'}), mov_csc.data,[], 0.01); % mov_interp' > prctile(mov_interp, 70))


vec = ms.timestamps(1):(ms.timestamps(1)+ms.timestamps(2));
wake.time = ms.tvecs{2} - pre.t0; 
wake.tvec = wake.time; 
wake.time = wake.time*1000; % convert back to ms
wake.Binary = ms.Binary(vec,:); 
wake.RawTraces = ms.RawTraces(vec,:); 
% wake.detrendRaw = ms.detrendRaw(vec,:);
wake.FiltTraces = ms.FiltTraces(vec,:); 
wake.deconv = ms.deconv(vec,:); 
wake.denoise = ms.denoise(vec,:); 
wake.HD = MS_Load_v4HD(HD_wake);
wake.HD.tvec = wake.HD.tvec +ms.tvecs{2}(1); 
if exist("wake_evts", 'var')
    wake.nlx_ttl = sort([wake_evts.t{3} wake_evts.t{4}]); 
    wake.nlx_t0 = wake.nlx_ttl(1); 
    wake.csc = restrict(csc, wake.nlx_ttl(1),wake.nlx_ttl(end));
    wake.csc.t0 = wake.csc.tvec(1); 
    wake.nlx_ttl = wake.nlx_ttl - pre.nlx_t0; 
    wake.csc.tvec = wake.csc.tvec - pre.csc.t0;
    wake.csc = restrict(wake.csc, wake.tvec(1), wake.tvec(end)); 
end

vec = (length(ms.time) - length(ms.tvecs{3}))+1:length(ms.time);
post.t0 = ms.tvecs{3}(1); % get the time prime
post.time = ms.tvecs{3} - pre.t0;  
post.tvec = post.time; 
post.time = post.time*1000; % convert back to ms
post.Binary = ms.Binary(vec,:); 
post.RawTraces = ms.RawTraces(vec,:); 
% post.detrendRaw = ms.detrendRaw(vec,:); 
post.FiltTraces = ms.FiltTraces(vec, :); 
post.deconv = ms.deconv(vec,:); 
post.denoise = ms.denoise(vec,:); 
post.HD = MS_Load_v4HD(HD_post);
post.HD.tvec = post.HD.tvec +ms.tvecs{3}(1); 
post.nlx_ttl = sort([post_evts.t{3} post_evts.t{4}]); 
post.nlx_t0 = post.nlx_ttl(1); 
post.csc = restrict(csc, post.nlx_ttl(1),post.nlx_ttl(end));
post.csc.t0 = post.csc.tvec(1); 
post.nlx_ttl = post.nlx_ttl - pre.nlx_t0; 
post.csc.tvec = post.csc.tvec - pre.csc.t0; 
post.csc = restrict(post.csc, post.tvec(1), post.tvec(end)); 

% get hypno for pre
mov_interp = interp1(post.HD.tvec,post.HD.data(4,:), post.csc.tvec);
mov_csc = post.csc;
mov_csc.data = mov_interp'; 
mov_csc.label = {'move'}; 
mov_csc.cfg.hdr = mov_csc.cfg.hdr{1}; 
[post.hypno, ~, post.mov] = MS_get_hypno_v4(MS_select_tsd(post.csc, {'CSC1.ncs'}), mov_csc.data,[], .010); % mov_interp' > prctile(mov_interp, 70))



%% split out the REM and SW into two vectors

pre.REM.Binary = []; pre.REM.RawTraces = []; 
pre.REM.deconv = []; pre.REM.denoise = []; 
% pre.REM.detrendRaw = []; 
pre.REM.FiltTraces = []; 
pre.REM.tvec = []; 

for ii = 1:length(pre.hypno.cfg.REM.tstart)

    this_s_idx = nearest_idx3(pre.hypno.cfg.REM.tstart(ii),pre.tvec); 
        this_e_idx = nearest_idx3(pre.hypno.cfg.REM.tend(ii),pre.tvec); 
    

    pre.REM.Binary = [pre.REM.Binary; pre.Binary(this_s_idx:this_e_idx,:)]; 
    pre.REM.RawTraces = [pre.REM.RawTraces; pre.RawTraces(this_s_idx:this_e_idx,:)]; 
    % pre.REM.detrendRaw = [pre.REM.detrendRaw ;pre.detrendRaw(this_s_idx:this_e_idx,:)]; 
    pre.REM.FiltTraces = [pre.REM.FiltTraces ;pre.FiltTraces(this_s_idx:this_e_idx,:)]; 
    pre.REM.deconv = [pre.REM.deconv; pre.deconv(this_s_idx:this_e_idx,:)]; 
    pre.REM.denoise = [pre.REM.denoise; pre.denoise(this_s_idx:this_e_idx,:)]; 
    pre.REM.tvec = [pre.REM.tvec; pre.tvec(this_s_idx:this_e_idx,:)]; 

end

% post
post.REM.Binary = []; post.REM.RawTraces = []; 
post.REM.deconv = []; post.REM.denoise = []; 
% post.REM.detrendRaw = [];  
post.REM.FiltTraces = []; 
post.REM.tvec = []; 
for ii = 1:length(post.hypno.cfg.REM.tstart)
    
    this_s_idx = nearest_idx3(post.hypno.cfg.REM.tstart(ii),post.tvec); 
    this_e_idx = nearest_idx3(post.hypno.cfg.REM.tend(ii),post.tvec); 

    post.REM.Binary = [post.REM.Binary; post.Binary(this_s_idx:this_e_idx,:)]; 
    post.REM.RawTraces = [post.REM.RawTraces; post.RawTraces(this_s_idx:this_e_idx,:)]; 
    % post.REM.detrendRaw = [post.REM.detrendRaw ;post.detrendRaw(this_s_idx:this_e_idx,:)]; 
    post.REM.FiltTraces = [post.REM.FiltTraces ;post.FiltTraces(this_s_idx:this_e_idx,:)]; 
    post.REM.deconv = [post.REM.deconv; post.deconv(this_s_idx:this_e_idx,:)]; 
    post.REM.denoise = [post.REM.denoise; post.denoise(this_s_idx:this_e_idx,:)]; 
    post.REM.tvec = [post.REM.tvec; post.tvec(this_s_idx:this_e_idx,:)]; 

end

% SWS
pre.SWS.Binary = []; pre.SWS.RawTraces = []; 
pre.SWS.deconv = []; pre.SWS.denoise = []; 
% pre.SWS.detrendRaw = []; 
pre.SWS.FiltTraces = []; 
pre.SWS.tvec = []; 
for ii = 1:length(pre.hypno.cfg.SWS.tstart)

    this_s_idx = nearest_idx3(pre.hypno.cfg.SWS.tstart(ii),pre.tvec); 
    this_e_idx = nearest_idx3(pre.hypno.cfg.SWS.tend(ii),pre.tvec); 

    pre.SWS.Binary = [pre.SWS.Binary; pre.Binary(this_s_idx:this_e_idx,:)]; 
    pre.SWS.RawTraces = [pre.SWS.RawTraces; pre.RawTraces(this_s_idx:this_e_idx,:)]; 
    % pre.SWS.detrendRaw = [pre.SWS.detrendRaw ;pre.detrendRaw(this_s_idx:this_e_idx,:)]; 
    pre.SWS.FiltTraces = [pre.SWS.FiltTraces ;pre.FiltTraces(this_s_idx:this_e_idx,:)]; 
    pre.SWS.deconv = [pre.SWS.deconv; pre.deconv(this_s_idx:this_e_idx,:)]; 
    pre.SWS.denoise = [pre.SWS.denoise; pre.denoise(this_s_idx:this_e_idx,:)]; 
    pre.SWS.tvec = [pre.SWS.tvec; pre.tvec(this_s_idx:this_e_idx,:)]; 

end

% SWS post
post.SWS.Binary = []; post.SWS.RawTraces = []; 
post.SWS.deconv = []; post.SWS.denoise = []; 
post.SWS.FiltTraces = []; 
post.SWS.tvec = []; 
for ii = 1:length(post.hypno.cfg.SWS.tstart)

    this_s_idx = nearest_idx3(post.hypno.cfg.SWS.tstart(ii),post.tvec); 

    this_e_idx = nearest_idx3(post.hypno.cfg.SWS.tend(ii), post.tvec); 

    post.SWS.Binary = [post.SWS.Binary; post.Binary(this_s_idx:this_e_idx,:)]; 
    post.SWS.RawTraces = [post.SWS.RawTraces; post.RawTraces(this_s_idx:this_e_idx,:)]; 
    % post.SWS.detrendRaw = [post.SWS.detrendRaw ;post.detrendRaw(this_s_idx:this_e_idx,:)]; 
    post.SWS.FiltTraces = [post.SWS.FiltTraces ;post.FiltTraces(this_s_idx:this_e_idx,:)]; 
    post.SWS.deconv = [post.SWS.deconv; post.deconv(this_s_idx:this_e_idx,:)]; 
    post.SWS.denoise = [post.SWS.denoise; post.denoise(this_s_idx:this_e_idx,:)]; 
    post.SWS.tvec = [post.SWS.tvec; post.tvec(this_s_idx:this_e_idx,:)]; 

end
%% try the assembly code

opts.threshold.method = 'MarcenkoPastur';
opts.Patterns.method = 'ICA';
opts.Patterns.number_of_iterations = 500;
opts.threshold.permutations_percentile= 95;
opts.threshold.number_of_permutations= 500;

bin_s = [.5 1 1.5 2]; 

if exist("behav", 'var')
    behav.time = (behav.time*1000)+wake.time(1); 
behav = MS_align_data(behav, wake); 

mov_idx = behav.speed > 9; 

else
mov_idx = ones(size(wake.time)); 
end

%%
for iB = 1:length(bin_s)

[A_temp{iB}, A_proj{iB}, wake_data{iB}, wake_tvec{iB}, A_opts{iB},W_thresh{iB}, Shuff_struct{iB}] = MS_PCA_ICA_only(wake, mov_idx, bin_s(iB),'binary', opts);


%%

[P_temp{iB}, P_proj{iB}, P_pos{iB}] = MS_Asmbly_select(A_temp{iB}, A_proj{iB}, 2);

fprintf('[%.0f/%.0f = %.0f%%] Assemblies had cells with positive weights (%.2fs binsize)\n',size(P_temp{iB},2),size(A_temp{iB},2),  (size(P_temp{iB},2)/size(A_temp{iB},2))*100, bin_s(iB))

%% Load the REM data and compare it to the wake
cfg_ReAct.nShuff = 500;
cfg_ReAct.thresh = 99;

    % pre REM using wake
    [REM_pre_proj{iB},REM_pre_stats{iB}, REM_pre_data{iB}, REM_pre_tvec{iB}, REM_pre_shuff{iB}] = MS_Asmbly_ReAct(cfg_ReAct, pre.REM.Binary, P_temp{iB} ,wake,  bin_s(iB));

    % post REM using wake
    [REM_post_proj{iB}, REM_post_stats{iB}, REM_post_data{iB}, REM_post_tvec{iB},REM_post_shuff{iB}] = MS_Asmbly_ReAct(cfg_ReAct,post.REM.Binary, P_temp{iB} ,wake,  bin_s(iB));


    % pre REM using wake
    [SWS_pre_proj{iB},SWS_pre_stats{iB}, SWS_pre_data{iB}, SWS_pre_tvec{iB}, SWS_pre_shuff{iB}] = MS_Asmbly_ReAct(cfg_ReAct, pre.SWS.Binary, P_temp{iB} ,wake,  bin_s(iB));

    % post REM using wake
    [SWS_post_proj{iB}, SWS_post_stats{iB}, SWS_post_data{iB}, SWS_post_tvec{iB},SWS_post_shuff{iB}] = MS_Asmbly_ReAct(cfg_ReAct,post.SWS.Binary, P_temp{iB} ,wake,  bin_s(iB));


% add the shuffles
[A_Shuff] = MS_Asbmly_Shuff(wake_data{iB}, wake_tvec{iB});

[A_W_Shuff] = MS_Asbmly_Weight_Shuff(P_temp{iB},wake_data{iB},wake_tvec{iB});


    %% collect the outputs
    A_out{iB} = []; 
    A_out{iB}.info = info;
    A_out{iB}.opts = opts;
    A_out{iB}.cfg_React = cfg_ReAct; 
    A_out{iB}.wake_data = wake_data{iB}; 
    A_out{iB}.wake_tvec = wake_tvec{iB}; 
    A_out{iB}.A_temp = A_temp{iB}; 
    A_out{iB}.A_proj = A_proj{iB};
    A_out{iB}.A_Shuff = A_Shuff; 
    A_out{iB}.A_W_Shuff = A_W_Shuff; 
    A_out{iB}.W_thresh = W_thresh{iB}; 
    A_out{iB}.Shuff_struct = Shuff_struct{iB}; 
    A_out{iB}.P_temp = P_temp{iB}; 
    A_out{iB}.P_proj = P_proj{iB}; 
    A_out{iB}.P_pos = P_pos{iB}; 

    A_out{iB}.REM_pre_data = REM_pre_data{iB};
    A_out{iB}.REM_pre_tvec = REM_pre_tvec{iB}; 
    A_out{iB}.REM_pre_proj = REM_pre_proj{iB}; 
    A_out{iB}.REM_pre_stats = REM_pre_stats{iB}; 
    A_out{iB}.REM_pre_shuff = REM_pre_shuff{iB}; 

    A_out{iB}.REM_post_data = REM_post_data{iB};
    A_out{iB}.REM_post_tvec = REM_post_tvec{iB}; 
    A_out{iB}.REM_post_proj = REM_post_proj{iB}; 
    A_out{iB}.REM_post_stats = REM_post_stats{iB}; 
    A_out{iB}.REM_post_shuff = REM_post_shuff{iB}; 

    A_out{iB}.SWS_pre_data = SWS_pre_data;
    A_out{iB}.SWS_pre_tvec = SWS_pre_tvec; 
    A_out{iB}.SWS_pre_proj = SWS_pre_proj{iB}; 
    A_out{iB}.SWS_pre_stats = SWS_pre_stats{iB}; 
    A_out{iB}.SWS_pre_shuff = SWS_pre_shuff{iB}; 

    A_out{iB}.SWS_post_data = SWS_post_data;
    A_out{iB}.SWS_post_tvec = SWS_post_tvec; 
    A_out{iB}.SWS_post_proj = SWS_post_proj{iB}; 
    A_out{iB}.SWS_post_stats = SWS_post_stats{iB}; 
    A_out{iB}.SWS_post_shuff = SWS_post_shuff{iB}; 
end

%%
data = []; 
data.info = info;
data.pre = pre; 
data.wake = wake;
data.post = post; 
if exist('behav', 'var')
    data.behav = behav;
end
%% save the intermediate files
if ispc; inter_dir = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\inter'; end

save([inter_dir filesep info.subject '_' info.session '.mat'], "A_out", "data", '-v7.3')
%% quick check

iB = 1

m = 6; n = 4; 
figure(1001)
clf
ax = [];
ax(1) = subplot(m,n,[1 5]);
imagesc(REM_pre_tvec{iB},1:size(REM_pre_data{iB},2), REM_pre_data{iB}')
ax(2) = subplot(m,n,9);
plot(REM_pre_tvec{iB}, REM_pre_proj{iB})
ylim([0 100])
yline(REM_pre_stats{iB}.R_thresh)
xlim([REM_pre_tvec{iB}(1) REM_pre_tvec{iB}(end)])
linkaxes(ax, 'x')

ax2(1) = subplot(m,n,[2 6]);
imagesc(wake_tvec{iB},1:size(wake_data{iB},2), wake_data{iB}')
ax2(2) = subplot(m,n,10);
plot(wake_tvec{iB}, A_out{iB}.P_proj)
ylim([0 100])
yline(W_thresh{iB})
xlim([wake_tvec{iB}(1) wake_tvec{iB}(end)])
linkaxes(ax2, 'x')

ax3(1) = subplot(m,n,[3 7]);
imagesc(REM_post_tvec{iB},1:size(REM_post_data{iB},2), REM_post_data{iB}')
ax3(2) = subplot(m,n,11);
plot(REM_post_tvec{iB}, REM_post_proj{iB})
ylim([0 100])
yline(REM_post_stats{iB}.R_thresh)
xlim([REM_post_tvec{iB}(1) REM_post_tvec{iB}(end)])
linkaxes(ax3, 'x')


ax5(1) = subplot(m,n,[13 17]);
imagesc(SWS_pre_tvec{iB},1:size(SWS_pre_data{iB},2), SWS_pre_data{iB}')
ax5(2) = subplot(m,n,21);
plot(SWS_pre_tvec{iB}, SWS_pre_proj{iB})
ylim([0 100])
yline(SWS_pre_stats{iB}.R_thresh)
xlim([SWS_pre_tvec{iB}(1) SWS_pre_tvec{iB}(end)])
linkaxes(ax5, 'x')

ax4(1) = subplot(m,n,[15 19]);
imagesc(SWS_post_tvec{iB},1:size(SWS_post_data{iB},2), SWS_post_data{iB}')
ax4(2) = subplot(m,n,23);
plot(SWS_post_tvec{iB}, SWS_post_proj{iB})
ylim([0 100])
yline(SWS_post_stats{iB}.R_thresh)
xlim([SWS_post_tvec{iB}(1) SWS_post_tvec{iB}(end)])
linkaxes(ax4, 'x')

fprintf('Pre mean = %.2fhz\n', mean(sum(pre.REM.Binary)./(length(pre.REM.Binary)/33)))
fprintf('wake mean = %.2fhz\n', mean(sum(wake.Binary)./(length(wake.Binary)/33)))
fprintf('Post mean = %.2fhz\n', mean(sum(post.REM.Binary)./(length(post.REM.Binary)/33)))


% count the reactivation rates per condition
for iB = 1:length(A_out)

    % [A_out{iB}.A_Shuff] = MS_Asbmly_Shuff(wake_data{iB}, wake_tvec{iB});
    % 
    % [A_out{iB}.A_W_Shuff] = MS_Asbmly_Weight_Shuff(P_temp{iB},wake_data{iB},wake_tvec{iB});

    Pre_n_Asmbly{iB} = sum(A_out{iB}.REM_pre_stats.p_val <0.05);
    wake_n_Asmbly{iB} = size(P_temp{iB},2);
    Post_n_Asmbly{iB} = sum(A_out{iB}.REM_post_stats.p_val <0.05);

    wake_r_per_Asmbly{iB} = (sum(A_out{iB}.P_proj > A_out{iB}.A_Shuff.w_thresh,2)./((A_out{iB}.wake_tvec(end) - A_out{iB}.wake_tvec(1))/60))';

    Pre_r_per_Asmbly{iB} = (A_out{iB}.REM_pre_stats.rate);
    
    Post_r_per_Asmbly{iB} = (A_out{iB}.REM_post_stats.rate);

    Pre_SWS_r_per_Asmbly{iB} = (A_out{iB}.SWS_pre_stats.rate);

    Post_SWS_r_per_Asmbly{iB} = (A_out{iB}.SWS_post_stats.rate);

    sig_idx{iB} = (A_out{iB}.REM_pre_stats.p_val <0.05) & (A_out{iB}.REM_post_stats.p_val <0.05);

end


subplot(m,n,[4 8])

MS_bar_w_err3(Pre_r_per_Asmbly{iB}', wake_r_per_Asmbly{iB}', Post_r_per_Asmbly{iB}', MS_linspecer(3), 1, 'anova2', 1:3, {'REM', 'wake', 'REM'});
ylabel('Rate'); 

subplot(m,n,[12 16])

MS_bar_w_err3(Pre_SWS_r_per_Asmbly{iB}', wake_r_per_Asmbly{iB}', Post_SWS_r_per_Asmbly{iB}', MS_linspecer(3), 1, 'anova2', 1:3, {'SWS', 'wake', 'SWS'});
ylabel('Rate'); 


subplot(m,n,20)

MS_bar_w_err(Pre_SWS_r_per_Asmbly{iB}', Pre_r_per_Asmbly{iB}', MS_linspecer(2), 1, 'ttest2', 1:2);
ylabel('Rate'); 
set(gca, 'Xticklabel', {'SWS-Pre', 'REM-Pre'}, 'XTickLabelRotation', 45)

subplot(m,n,24)

MS_bar_w_err(Post_SWS_r_per_Asmbly{iB}', Post_r_per_Asmbly{iB}', MS_linspecer(2), 1, 'ttest2', 1:2);
ylabel('Rate'); 
set(gca, 'Xticklabel', {'SWS-Post', 'REM-Post'}, 'XTickLabelRotation', 45)


%% get the mean activity around the tones/shocks




%% correlation plots?


R = corr(A_out{1}.wake_data);                          % or corrcoef(X)
[~, idx] = sort(mean(R, 1, 'omitmissing'), 'descend'); % use abs(R) if you care about magnitude
R_sorted = R(idx, idx);
R_sorted(logical(eye(size(R_sorted)))) = NaN;

wake_r = R_sorted; 

R = corr(A_out{1}.REM_pre_data{1});                          % or corrcoef(X)
R_sorted = R(idx, idx);
R_sorted(logical(eye(size(R_sorted)))) = NaN;

pre_r = R_sorted; 


R = corr(A_out{1}.REM_post_data{1});                          % or corrcoef(X)
R_sorted = R(idx, idx);
R_sorted(logical(eye(size(R_sorted)))) = NaN;

post_r= R_sorted; 

R = corr(A_out{1}.SWS_pre_data{1});                          % or corrcoef(X)
R_sorted = R(idx, idx);
R_sorted(logical(eye(size(R_sorted)))) = NaN;

pre_sws_r = R_sorted; 


R = corr(A_out{1}.SWS_post_data{1});                          % or corrcoef(X)
R_sorted = R(idx, idx);
R_sorted(logical(eye(size(R_sorted)))) = NaN;

post_sws_r= R_sorted; 

% wake vs pre and post REM
mask = triu(true(size(wake_r)), 1);

[p_r_w_rho, p_r_w_pval] = corr(pre_r(mask), wake_r(mask), 'Type','Spearman', 'Rows', 'complete'); 
fprintf('pre-wake Spearman r: %.4f, p-value: %.4e\n', p_r_w_rho, p_r_w_pval);

[post_r_w_rho, post_r_w_pval] = corr(post_r(mask), wake_r(mask), 'Type','Spearman', 'Rows', 'complete'); 
fprintf('wake - post, Spearman r: %.4f, p-value: %.4e\n', post_r_w_rho, post_r_w_pval);

[pre_r_post_rho, pre_r_post_pval] = corr(pre_r(mask), post_r(mask), 'Type','Spearman', 'Rows', 'complete'); 
fprintf('pre - post, Spearman r: %.4f, p-value: %.4e\n', pre_r_post_rho, post_r_w_pval);



[pre_s_w_rho, pre_s_w_pval] = corr(pre_sws_r(mask), wake_r(mask), 'Type','Spearman', 'Rows', 'complete'); 
fprintf('pre SWS wake, Spearman r: %.4f, p-value: %.4e\n', post_r_w_rho, post_r_w_pval);

[post_s_w_rho, post_s_w_pval] = corr(post_sws_r(mask), wake_r(mask), 'Type','Spearman', 'Rows', 'complete'); 
fprintf('wake - post SWS, Spearman r: %.4f, p-value: %.4e\n', post_s_w_rho, post_s_w_pval);


[pre_s_post_rho, pre_s_post_pval] = corr(pre_sws_r(mask), post_sws_r(mask), 'Type','Spearman', 'Rows', 'complete'); 
fprintf('pre SWS - post SWS, Spearman r: %.4f, p-value: %.4e\n', pre_s_post_rho, post_s_w_pval);


figure(1002); 
clf
subplot(2,3,1)
imagesc(pre_r)
clim([0 1])
axis square
xlabel('REM pre')

subplot(2,3,2)
imagesc(wake_r)
clim([0  1])
axis square
xlabel('Wake')

subplot(2,3,3)
imagesc(post_r)
clim([0 1])
axis square
xlabel('REM post')

subplot(2,3,4)
imagesc(pre_sws_r)
clim([0  1])
axis square
xlabel('SWS pre')

subplot(2,3,6)
imagesc(post_sws_r)
clim([0 1])
axis square
xlabel('SWS post')