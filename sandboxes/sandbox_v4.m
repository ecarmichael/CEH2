%% Master_JK_TFC



%% process a session

ms_dir = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22' ; 
csc_dir = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\JKA_HPC_05\customEntValHere\JKA_05_07_2025_04_22_TFC1'; 
HD_pre = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22\10_11_58\My_V4_Miniscope'; 
HD_wake = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22\12_45_28\My_V4_Miniscope'; 
HD_post = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\TFC\JKA_HPC_05\customEntValHere\2025_04_22\13_22_30\My_V4_Miniscope';
% get the NLX
cd(csc_dir)
evts = MS_LoadEvents(); 
pre_evts = restrict(evts, evts.t{1}(1), evts.t{2}(1));
post_evts = restrict(evts, evts.t{2}(1), evts.t{2}(2));


cfg_csc.desired_sampling_frequency = 2000; 
csc = MS_LoadCSC(cfg_csc)

% filter the signal into theta and delta


% get the miniscope

load([ms_dir filesep 'ms.mat']); 

% split
pre.t0 = ms.tvecs{1}(1); % get the time prime
pre.time = ms.tvecs{1} - ms.tvecs{1}(1);  
pre.Binary = ms.Binary(1:ms.timestamps(1)+1,:); 
pre.RawTraces = ms.RawTraces(1:ms.timestamps(1)+1,:); 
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
mov_interp = interp1(pre.HD.tvec,pre.HD.data(4,:), pre.csc.tvec);

% get hypno for pre
MS_get_hypno(pre.csc, mov_interp, mov_interp > prctile(mov_interp, 50))


vec = ms.timestamps(1):(ms.timestamps(1)+ms.timestamps(2));
wake.time = ms.tvecs{2} - pre.t0; 
wake.Binary = ms.Binary(vec,:); 
wake.RawTraces = ms.RawTraces(vec,:); 
wake.deconv = ms.deconv(vec,:); 
wake.denoise = ms.denoise(vec,:); 
wake.HD = MS_Load_v4HD(HD_wake);
wake.HD.tvec = wake.HD.tvec +ms.tvecs{2}(1); 

vec = (length(ms.time) - length(ms.tvecs{3}))+1:length(ms.time);
post.t0 = ms.tvecs{3}(1); % get the time prime
post.time = ms.tvecs{3} - pre.t0;  
post.Binary = ms.Binary(vec,:); 
post.RawTraces = ms.RawTraces(vec,:); 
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

%% try the assembly code

opts.threshold.method = 'MarcenkoPastur';
opts.Patterns.method = 'ICA';
opts.Patterns.number_of_iterations = 500;
opts.threshold.permutations_percentile= 95;
opts.threshold.number_of_permutations= 500;

[A_temp, A_proj, wake_data, wake_tvec, A_opts,W_thresh, Shuff_struct] = MS_PCA_ICA_only(wake, zeros(size(wake.time)), .5,'binary', opts);
