%% sandbox_JC_Assembly

% collect the raw and detrend files;
inter_dir = 'C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter\Dec_2026';
data_dir = 'C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\JisooProject2020\2020_Results_aftercutting\Across_episodes\Inter';
ms_dir = 'C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter'; %where the original data structure lives.
cd(data_dir)
sub_list = dir('pv*');

for iSub = length(sub_list):-1:1
    cd([data_dir filesep sub_list(iSub).name]);


    LT_list = dir('*LTD*');
    HAT_list= dir('*HATD*');
    sess_list=[LT_list; HAT_list];


    for iS  = length(sess_list):-1:1
        if strcmpi(sess_list(iS).name(end), '3')
            continue
        end

      
        cd([data_dir filesep sub_list(iSub).name filesep sess_list(iS).name]);

        warning off

        this_file = strsplit(lower(sess_list(iS).name), 'pv');

        if ~exist([ms_dir filesep 'pv' upper(this_file{2}) '_data.mat'], 'file') || ~exist('all_RawTraces_pre_REM.mat', 'file')
            disp(['skipping '  upper(this_file{2})])
            continue
        else

        % load the ms and behav
        load([ms_dir filesep 'pv' upper(this_file{2}) '_data.mat'], 'ms', 'behav')
        

        for ii = size(ms.RawTraces,2):-1:1
            [ms.Binary(:,ii), ms.FiltTraces(:,ii)] = extract_binary(ms.RawTraces(:,ii), 30, 2);

            [ms.denoise(:,ii),ms.deconv(:,ii)] = deconvolveCa(ms.FiltTraces(:,ii),...
                'foopsi', 'ar2', 'smin', -2.5, 'optimize_pars', true, 'optimize_b', true);
        end


        % REM data
        load('all_RawTraces_pre_REM.mat')
        load('all_RawTraces_post_REM.mat')

        % recompute the binary ad deconv from PRE Raw
        for ii = size(all_RawTraces_pre_REM,2):-1:1
            [all_binary_REM(:,ii), all_FiltTraces_REM(:,ii)] = extract_binary([all_RawTraces_pre_REM(:,ii); all_RawTraces_post_REM(:,ii)], 30, 2);

            [all_denoise_REM(:,ii),all_deconv_REM(:,ii)] = deconvolveCa(all_FiltTraces_REM(:,ii),...
                'foopsi', 'ar2', 'smin', -2.5, 'optimize_pars', true, 'optimize_b', true);
        end

        all_binary_pre_REM = all_binary_REM(1:length(all_RawTraces_pre_REM),:);
        all_binary_post_REM = all_binary_REM(end-length(all_RawTraces_post_REM)+1:end,:);

        all_FiltTraces_pre_REM = all_FiltTraces_REM(1:length(all_RawTraces_pre_REM),:);
        all_FiltTraces_post_REM = all_FiltTraces_REM(end-length(all_RawTraces_post_REM)+1:end,:);

        all_denoise_pre_REM = all_denoise_REM(1:length(all_RawTraces_pre_REM),:);
        all_denoise_post_REM = all_denoise_REM(end-length(all_RawTraces_post_REM)+1:end,:);

        all_deconv_pre_REM = all_deconv_REM(1:length(all_RawTraces_pre_REM),:);
        all_deconv_post_REM = all_deconv_REM(end-length(all_RawTraces_post_REM)+1:end,:);



        % SWS
        load('all_RawTraces_pre_SW.mat')
        load('all_RawTraces_post_SW.mat')

        % recompute the binary ad deconv from PRE Raw
        for ii = size(all_RawTraces_pre_SW,2):-1:1
            [all_binary_SW(:,ii), all_FiltTraces_SW(:,ii)] = extract_binary([all_RawTraces_pre_SW(:,ii); all_RawTraces_post_SW(:,ii)], 30, 2);

            [all_denoise_SW(:,ii),all_deconv_SW(:,ii)] = deconvolveCa(all_FiltTraces_SW(:,ii),...
                'foopsi', 'ar2', 'smin', -2.5, 'optimize_pars', true, 'optimize_b', true);
        end

        all_binary_pre_SW = all_binary_SW(1:length(all_RawTraces_pre_SW),:);
        all_binary_post_SW = all_binary_SW(end-length(all_RawTraces_post_SW)+1:end,:);

        all_FiltTraces_pre_SW = all_FiltTraces_SW(1:length(all_RawTraces_pre_SW),:);
        all_FiltTraces_post_SW = all_FiltTraces_SW(end-length(all_RawTraces_post_SW)+1:end,:);

        all_denoise_pre_SW = all_denoise_SW(1:length(all_RawTraces_pre_SW),:);
        all_denoise_post_SW = all_denoise_SW(end-length(all_RawTraces_post_SW)+1:end,:);

        all_deconv_pre_SW = all_deconv_SW(1:length(all_RawTraces_pre_SW),:);
        all_deconv_post_SW = all_deconv_SW(end-length(all_RawTraces_post_SW)+1:end,:);


        load('all_seg_idx.mat');

        sess = strsplit(sess_list(iS).name, '_');
        info = [];
        info.subject = sub_list(iSub).name;
        info.session = sess{end};
        info.nCells = ms.numNeurons;
        info.dur_preREM = size(all_binary_pre_REM,1)/30/60;%min
        info.dur_postREM = size(all_binary_post_REM,1)/30/60;%min

        fprintf('Saving %s   %s ...\n',[ 'pv' upper(this_file{2})])
        save([inter_dir filesep sess{end-1} '_' sess{end} '_data.mat'], 'ms', 'behav',...
            'all_deconv_pre_REM', 'all_deconv_post_REM',...
            'all_denoise_pre_REM', 'all_denoise_post_REM',...
            'all_binary_pre_REM', 'all_binary_post_REM',...
            'all_FiltTraces_pre_REM', 'all_FiltTraces_post_REM',...
            'all_RawTraces_pre_REM', 'all_RawTraces_post_REM',...
            'all_deconv_pre_SW', 'all_deconv_post_SW',...
            'all_denoise_pre_SW', 'all_denoise_post_SW',...
            'all_binary_pre_SW', 'all_binary_post_SW',...
            'all_RawTraces_pre_SW', 'all_RawTraces_post_SW',...
            'all_FiltTraces_pre_SW', 'all_FiltTraces_post_SW',...
            'all_seg_idx', 'info')
        warning on


        % plot some sample cells

        figure((iS*100)+iS)
        clf
        subplot(2,1,1)
        MS_REM_sample_figure(24, ms, all_RawTraces_pre_REM, all_RawTraces_post_REM, all_FiltTraces_pre_REM, all_FiltTraces_post_REM,...
            all_binary_pre_REM, all_binary_post_REM, all_denoise_pre_REM, all_denoise_post_REM, ...
            all_deconv_pre_REM, all_deconv_post_REM)
        title([sess{end-1} '_' sess{end} '_cell: 24'])

        subplot(2,1,2)
        MS_REM_sample_figure(124, ms, all_RawTraces_pre_REM, all_RawTraces_post_REM, all_FiltTraces_pre_REM, all_FiltTraces_post_REM,...
            all_binary_pre_REM, all_binary_post_REM, all_denoise_pre_REM, all_denoise_post_REM, ...
            all_deconv_pre_REM, all_deconv_post_REM)
        title([sess{end-1} '_' sess{end} '_cell: 124'])
        saveas(gcf, [inter_dir filesep 'checks' filesep sess{end-1} '_' sess{end} '_sample.fig'])



        clearvars -except iS iSub ms_dir sess_list sub_list data_dir inter_dir HAT_list LT_list
        end
    end
end
% end


%% test plot
ii = 256;
figure(1011)
clf
hold on
plot(all_RawTraces_pre_REM(:,ii), 'k')
plot(all_FiltTraces_pre_REM(:,ii), 'm')

plot(all_binary_pre_REM(:,ii)/10, 'r')
plot(all_denoise_pre_REM(:,ii), 'b')
plot(all_deconv_pre_REM(:,ii), 'c')
legend('Raw', 'Binary', 'Denoised', 'Deconvolved')


plot((1:length(ms.RawTraces(:,ii)))+length(all_binary_pre_REM),ms.RawTraces(:,ii), 'k')
plot((1:length(ms.RawTraces(:,ii)))+length(all_binary_pre_REM),ms.FiltTraces(:,ii), 'm')

plot((1:length(ms.RawTraces(:,ii)))+length(all_binary_pre_REM),ms.Binary(:,ii)/10, 'r')
plot((1:length(ms.RawTraces(:,ii)))+length(all_binary_pre_REM),ms.denoise(:,ii), 'b')
plot((1:length(ms.RawTraces(:,ii)))+length(all_binary_pre_REM),ms.deconv(:,ii), 'c')

vec = (1:length(all_binary_post_REM(:,ii)))+length(all_binary_pre_REM)+length(ms.Binary(:,ii));

plot(vec,all_RawTraces_post_REM(:,ii), 'k')
plot(vec,all_FiltTraces_post_REM(:,ii), 'm')

plot(vec,all_binary_post_REM(:,ii)/10, 'r')
plot(vec,all_denoise_post_REM(:,ii), 'b')
plot(vec,all_deconv_post_REM(:,ii), 'c')


vline(length(all_binary_pre_REM))
vline(length(all_binary_pre_REM)+length(ms.Binary(:,ii)))


%% get the number of transients

for ii = size(all_binary_pre_REM,2):-1:1
    pre_evts = findpeaks(all_binary_pre_REM(:,ii));
    pre_rate(ii) = length(pre_evts)/(length(all_binary_pre_REM)/33); 

    wake_evts = findpeaks(ms.Binary(:,ii));
    wake_rate(ii) = length(wake_evts)/(ms.time(end)/1000); 

    post_evts = findpeaks(all_binary_post_REM(:,ii));
    post_rate(ii) = length(post_evts)/(length(all_binary_post_REM)/33); 
end

fprintf('Pre mean = %.2fhz\n', mean(pre_rate))
fprintf('wake mean = %.2fhz\n', mean(wake_rate))
fprintf('Post mean = %.2fhz\n', mean(post_rate))



fprintf('Pre mean = %.2fhz\n', mean(sum(all_binary_pre_REM)./(length(all_binary_pre_REM)/33)))
fprintf('wake mean = %.2fhz\n', mean(sum(ms.Binary)./(length(ms.Binary)/33)))
fprintf('Post mean = %.2fhz\n', mean(sum(all_binary_post_REM)./(length(all_binary_post_REM)/33)))

%%

cd('C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter')


load('C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter\pv1043_LTD1_data.mat')

% MS_PCA_ICA_no_fig(

% MS_PCA_ICA_CA([], ms, behav)

%%

inter_dir = 'C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter';
data_dir = 'C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\Inter';

cd(inter_dir)
f_list = dir('*data.mat');

for iF = length(f_list):-1:1

    load([inter_dir filesep f_list(iF).name]);

    sub = info.subject;
    sess = info.session;

    cd([data_dir filesep lower(sub)])

    s_dir = dir(['*' sess]);

    cd([data_dir filesep upper(sub) filesep s_dir.name]);


    %append the deconv REM data

    load('all_detrendRaw_pre_REM.mat')
    load('all_detrendRaw_post_REM.mat')
    load('all_seg_idx.mat');

    all_denoise_pre_REM = []; all_deconv_pre_REM = [];
    parfor iChan = 1:size(all_detrendRaw_pre_REM,2)
        tic;
        [denoise,deconv] = deconvolveCa(all_detrendRaw_pre_REM(:,iChan), 'foopsi', 'ar2', 'smin', -2.5, 'optimize_pars', true, 'optimize_b', true);
        toc;
        all_denoise_pre_REM(:,iChan) = denoise;    all_deconv_pre_REM(:,iChan) = deconv;
    end

    all_denoise_post_REM = []; all_deconv_post_REM = [];
    parfor iChan = 1:size(all_detrendRaw_post_REM,2)
        tic;
        [denoise,deconv] = deconvolveCa(all_detrendRaw_post_REM(:,iChan), 'foopsi', 'ar2', 'smin', -2.5, 'optimize_pars', true, 'optimize_b', true);
        toc;
        all_denoise_post_REM(:,iChan) = denoise;    all_deconv_post_REM(:,iChan) = deconv;
    end


    fprintf('Saving %s   %s ...\n', info.subject, info.session)
    save([inter_dir filesep info.subject '_' info.session '_data.mat'], 'ms', 'behav',...
        'all_deconv_pre_REM', 'all_deconv_post_REM',...
        'all_denoise_pre_REM', 'all_denoise_post_REM',...
        'all_binary_pre_REM', 'all_binary_post_REM',...
        'all_seg_idx', 'info')
    warning on

    clear all_* ms behav info
end

%%
inter_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter';
data_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\Inter';

cd(inter_dir)
f_list = dir('*data.mat');

for iF = length(f_list):-1:1

    load([inter_dir filesep f_list(iF).name]);

    sub = info.subject;
    sess = info.session;

    cd([data_dir filesep lower(sub)])

    s_dir = dir(['*' sess]);

    cd([data_dir filesep upper(sub) filesep s_dir.name]);


    %append the deconv REM data

    load('all_detrendRaw_pre_REM.mat')
    load('all_detrendRaw_post_REM.mat')


    fprintf('Saving %s   %s ...\n', info.subject, info.session)
    save([inter_dir filesep info.subject '_' info.session '_data.mat'], 'ms', 'behav',...
        'all_deconv_pre_REM', 'all_deconv_post_REM',...
        'all_denoise_pre_REM', 'all_denoise_post_REM',...
        'all_binary_pre_REM', 'all_binary_post_REM',...
        'all_detrendRaw_pre_REM', 'all_detrendRaw_post_REM',...
        'all_seg_idx', 'info')
    warning on

    clear all_* ms behav info
end


%% get the trimmed LFP data

% collect the raw and detrend files;
inter_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter';
data_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\JisooProject2020\2020_Results_aftercutting\Across_episodes\Inter';
cd(data_dir)
sub_list = dir('pv*');

for iSub = length(sub_list):-1:1
    cd([data_dir filesep sub_list(iSub).name]);


    for iSub = length(sub_list):-1:1
        cd([data_dir filesep sub_list(iSub).name]);


        LT_list = dir('*LTD*');
        HAT_list= dir('*HATD*');
        sess_list=[LT_list; HAT_list];


        for iS  = length(sess_list):-1:1
            if strcmpi(sess_list(iS).name(end), '3')
                continue
            end

            cd([data_dir filesep sub_list(iSub).name filesep sess_list(iS).name]);

            if ~exist('ms_resize.mat', 'file')
                continue
            end

            warning off
            load('ms_resize.mat')

            % grab all the trimmed LFP data;

            sws_lfp_pre = []; sws_emg_pre = []; sws_tvec_pre = []; sws_ttls_pre =[];
            sws_lfp_post = []; sws_emg_post = []; sws_tvec_post = []; sws_ttls_post =[];
            rem_lfp_pre = []; rem_emg_pre = []; rem_tvec_pre = []; rem_ttls_pre = [];
            rem_lfp_post = []; rem_emg_post = []; rem_tvec_post = []; rem_ttls_post = [];

            for iR = 1:length(ms_seg_resize.NLX_csc)

                if strcmp(ms_seg_resize.hypno_label{iR}, 'SW') && strcmp(ms_seg_resize.pre_post{iR}, 'pre')
                    sws_lfp_pre = [sws_lfp_pre, ms_seg_resize.NLX_csc{iR}.data(2,:)];
                    sws_emg_pre = [sws_emg_pre, ms_seg_resize.NLX_csc{iR}.data(1,:)];
                    sws_tvec_pre = [sws_tvec_pre, ms_seg_resize.NLX_csc{iR}.tvec'];
                    sws_ttls_pre = [sws_ttls_pre, ms_seg_resize.NLX_evt{iR}.t{end}];

                elseif strcmp(ms_seg_resize.hypno_label{iR}, 'SW') && strcmp(ms_seg_resize.pre_post{iR}, 'post')
                    sws_lfp_post = [sws_lfp_post, ms_seg_resize.NLX_csc{iR}.data(2,:)];
                    sws_emg_post = [sws_emg_post, ms_seg_resize.NLX_csc{iR}.data(1,:)];
                    sws_tvec_post = [sws_tvec_post, ms_seg_resize.NLX_csc{iR}.tvec'];
                    sws_ttls_post = [sws_ttls_post, ms_seg_resize.NLX_evt{iR}.t{end}];


                elseif strcmp(ms_seg_resize.hypno_label{iR}, 'REM') && strcmp(ms_seg_resize.pre_post{iR}, 'pre')
                    rem_lfp_pre = [rem_lfp_pre, ms_seg_resize.NLX_csc{iR}.data(2,:)];
                    rem_emg_pre = [rem_emg_pre, ms_seg_resize.NLX_csc{iR}.data(1,:)];
                    rem_tvec_pre = [rem_tvec_pre, ms_seg_resize.NLX_csc{iR}.tvec'];
                    rem_ttls_pre = [rem_ttls_pre, ms_seg_resize.NLX_evt{iR}.t{end}];

                elseif strcmp(ms_seg_resize.hypno_label{iR}, 'REM') && strcmp(ms_seg_resize.pre_post{iR}, 'post')
                    rem_lfp_post = [rem_lfp_post, ms_seg_resize.NLX_csc{iR}.data(2,:)];
                    rem_emg_post = [rem_emg_post, ms_seg_resize.NLX_csc{iR}.data(1,:)];
                    rem_tvec_post = [rem_tvec_post, ms_seg_resize.NLX_csc{iR}.tvec'];
                    rem_ttls_post = [rem_ttls_post, ms_seg_resize.NLX_evt{iR}.t{end}];

                end

            end

            pre_rem = [rem_tvec_pre; rem_lfp_pre; rem_emg_pre];
            post_rem = [rem_tvec_post; rem_lfp_post; rem_emg_post];

            pre_sws = [sws_tvec_pre; sws_lfp_pre; sws_emg_pre];
            post_sws = [sws_tvec_post; sws_lfp_post; sws_emg_post];


            info = [];
            info.subject = sub_list(iSub).name;
            info.session = sess_list(iS).name;
            info.lfp = ms_seg_resize.NLX_csc{1}.cfg.hdr{1};
            info.session  = strsplit(info.session, '_');
            info.session = info.session{end};


            this_file = strsplit(sess_list(iS).name, 'pv');




            fname = [inter_dir filesep 'LFP' filesep 'lfp_' strrep(info.subject, 'PV', 'pv') '_'  info.session '.h5'];

            if exist(fname, 'file')
                delete(fname)
            end

            hdf5write(fname, '/mouse', string(strrep(info.subject, 'PV', 'pv')));
            hdf5write(fname, '/condition', string(info.session),'WriteMode', 'append');
            hdf5write(fname, '/chan_ids', {'tvec', 'lfp', 'emg'},'WriteMode', 'append');


            hdf5write(fname, '/pre_rem_lfp', double(pre_rem),'WriteMode', 'append');
            hdf5write(fname, '/post_rem_lfp', double(post_rem),'WriteMode', 'append');

            hdf5write(fname, '/pre_sws_lfp', double(pre_sws),'WriteMode', 'append');
            hdf5write(fname, '/post_sws_lfp', double(post_sws),'WriteMode', 'append');

            hdf5write(fname, '/pre_rem_ttl', double(rem_ttls_pre),'WriteMode', 'append');
            hdf5write(fname, '/post_rem_ttl', double(rem_ttls_post),'WriteMode', 'append');

            hdf5write(fname, '/pre_sws_ttl', double(sws_ttls_pre),'WriteMode', 'append');
            hdf5write(fname, '/post_sws_ttl', double(sws_ttls_post),'WriteMode', 'append');





            fprintf('Saving %s   %s ...\n', info.subject, info.session)
            %             save([inter_dir filesep info.subject '_' info.session '_data.mat'], 'ms', 'behav',...
            %                 'all_deconv_pre_REM', 'all_deconv_post_REM',...
            %                 'all_denoise_pre_REM', 'all_denoise_post_REM',...
            %                 'all_binary_pre_REM', 'all_binary_post_REM',...
            %                 'all_seg_idx', 'info')
            %             warning on
        end
    end
end

%% append the SWS data

inter_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter\PC9';
data_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Eric Carmichael\Inter';

cd(inter_dir)
f_list = dir('*data.mat');

for iF = length(f_list):-1:1

    load([inter_dir filesep f_list(iF).name]);

    sub = info.subject;
    sess = info.session;

    cd([data_dir filesep lower(sub)])

    s_dir = dir(['*' sess]);

    cd([data_dir filesep upper(sub) filesep s_dir.name]);


    %append the deconv REM data
    load('all_binary_pre_SW.mat')
    load('all_binary_post_SW.mat')


    fprintf('Saving %s   %s ...\n', info.subject, info.session)
    save([inter_dir filesep info.subject '_' info.session '_data.mat'], 'ms', 'behav',...
        'all_deconv_pre_REM', 'all_deconv_post_REM',...
        'all_denoise_pre_REM', 'all_denoise_post_REM',...
        'all_binary_pre_REM', 'all_binary_post_REM',...
        'all_detrendRaw_pre_REM', 'all_detrendRaw_post_REM',...
        'all_binary_pre_SW', 'all_binary_post_SW',...
        'all_seg_idx', 'info')

    clear all_* ms behav info
end
