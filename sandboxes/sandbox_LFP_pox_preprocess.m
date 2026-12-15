%% sandbox_LFP_pox_preprocess

if ispc
    data_dir = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\PoxR1\LFP';
else
    data_dir = '/Users/ecar/Williams Lab Dropbox/Williams Lab Team Folder/Eric/PoxR1/LFP';
end


%% loop over sessions

sess_list = dir([data_dir filesep 'Pox*']);

for ii = 1:length(sess_list)
    if contains(sess_list(ii).name, 'LT')
        continue
    else
        cfg_csc.desired_sampling_frequency = 2000;
        cd([sess_list(ii).folder filesep sess_list(ii).name])
        % cfg_csc.all_uneven = 1;
        this_csc = MS_LoadCSC(cfg_csc);


        parts = strsplit(sess_list(ii).name, '_');
        sub = parts{1};
        sess = strrep(sess_list(ii).name(length(parts{1})+2:end), '-', '_');


        % split based on cohort

        if contains(sub, 'Pox133a')
            %pox133a  CA1_1 SWR! no Sub SWR...
            idx = find(contains(this_csc.label, {'CSC2.ncs', 'CSC3.ncs', 'CSC6.ncs', 'CSC7.ncs'}));
            all_data.Pox133a.(['sess_' sess]).csc = MS_select_tsd(this_csc, idx);
            all_data.Pox133a.(['sess_' sess]).csc.label = {'Sub_1', 'Sub_2', 'CA1_1', 'CA1_2'};
            all_data.Pox133a.(['sess_' sess]).csc.ref = 4;

            %pox133b Sub2 SWR!
            idx = find(contains(this_csc.label, {'CSC9.ncs', 'CSC10.ncs', 'CSC12.ncs', 'CSC14.ncs' 'CSC15.ncs' 'CSC16.ncs'}));
            all_data.Pox133b.(['sess_' sess]).csc = MS_select_tsd(this_csc, idx);
            all_data.Pox133b.(['sess_' sess]).csc.label = {'Sub_1', 'Sub_2', 'REF', 'CA1_1', 'CA1_2', 'CA1_3'};
            all_data.Pox133b.(['sess_' sess]).csc.ref = 3;
            all_data.Pox133b.(['sess_' sess]).csc.sub = 2;


            % pox133b
            idx = find(contains(this_csc.label, {'CSC17.ncs', 'CSC18.ncs', 'CSC21.ncs', 'CSC22.ncs', 'CSC23.ncs', 'CSC24.ncs'}));
            all_data.Pox133c.(['sess_' sess]).csc = MS_select_tsd(this_csc, idx);
            all_data.Pox133c.(['sess_' sess]).csc.label = {'Sub_1', 'Sub_2', 'CA1_1', 'CA1_2', 'CA1_3', 'CA1_4'};
            all_data.Pox133c.(['sess_' sess]).csc.ref = [];
            all_data.Pox133c.(['sess_' sess]).csc.ca1 = 3;
            all_data.Pox133c.(['sess_' sess]).csc.sub = 2; 
        else
            all_data{ii}.cohort = 'KO';
        end
    end
end


%% load the LT sessions and get teh channels one by one to deal with uneven data
sess_list = dir([data_dir filesep 'Pox*LT*']);

for ii = 1:length(sess_list)

    cd([sess_list(ii).folder filesep sess_list(ii).name])

        evts = MS_LoadEvents(); 

        rec_iv = iv(evts.t{1}, evts.t{2}); 

        % loop over subjects and recording blocks

        cfg_csc.desired_sampling_frequency = 2000;

        cfg_csc.fc = {'CSC2.ncs', 'CSC3.ncs', 'CSC6.ncs', 'CSC7.ncs', 'CSC8.ncs'};  

        pox133a_csc =   MS_LoadCSC(cfg_csc); 
        pox133a_csc = restrict(pox133a_csc, rec_iv.tstart(1), rec_iv.tend(1)); 


        % extract pox133b
        csc_data =[]; len = []; 
        chan= [9:16]; 
        for iC = 1:length(chan)
            if exist(['CSC' num2str(chan(iC)) '.ncs'], 'file')
                cfg_csc.fc = {['CSC' num2str(chan(iC)) '.ncs']}; 
            this_csc = MS_LoadCSC(cfg_csc); 

            this_csc = restrict(this_csc, rec_iv.tstart(2), rec_iv.tend(2)); 
            
            csc_data{iC}.data = this_csc.data;
            csc_data{iC}.label = this_csc.label;
            csc_data{iC}.hdr = this_csc.cfg.hdr{1}; 
            len(iC) = length(this_csc.data); 
            end
        end

        pox133b_csc = this_csc;
        csc_data(len < max(len)) = []; 

        for iC = 1:length(csc_data)
        pox133b_csc.data(iC,:) = csc_data{iC}.data;
        pox133b_csc.label{iC} = csc_data{iC}.label{1};
        pox133b_csc.cfg.hdr{iC} = csc_data{iC}.hdr; 
        end


        % extract pox133c
        csc_data =[]; len = []; 
        chan= [17:24]; 
        for iC = 1:length(chan)
            if exist(['CSC' num2str(chan(iC)) '.ncs'], 'file')
                cfg_csc.fc = {['CSC' num2str(chan(iC)) '.ncs']}; 
                this_csc = MS_LoadCSC(cfg_csc); 

                this_csc = restrict(this_csc, rec_iv.tstart(3), rec_iv.tend(3)); 

                csc_data{iC}.data = this_csc.data;
                csc_data{iC}.label = this_csc.label;
                csc_data{iC}.hdr = this_csc.cfg.hdr{1}; 
                len(iC) = length(this_csc.data); 
            end
        end

        pox133c_csc = this_csc;
        csc_data(len < max(len)) = []; 

        for iC = 1:length(csc_data)
            pox133c_csc.data(iC,:) = csc_data{iC}.data;
            pox133c_csc.label{iC} = csc_data{iC}.label{1};
            pox133c_csc.cfg.hdr{iC} = csc_data{iC}.hdr; 
        end





% split into subjects

        parts = strsplit(sess_list(ii).name, '_');
        sub = parts{1};
        sess = strrep(sess_list(ii).name(length(parts{1})+2:end), '-', '_');


        % split based on cohort

        if contains(sub, 'Pox133a')
            %pox133a  CA1_1 SWR! no Sub SWR...
            % idx = find(contains(pox133a_csc.label, {'CSC2.ncs', 'CSC3.ncs', 'CSC6.ncs', 'CSC7.ncs'}));
            all_data.Pox133a.(['sess_' sess]).csc = pox133a_csc;
            all_data.Pox133a.(['sess_' sess]).csc.label = {'Sub_1', 'Sub_2', 'CA1_1', 'CA1_2'};
            all_data.Pox133a.(['sess_' sess]).csc.ref = 4;

            %pox133b Sub2 SWR!
            idx = find(contains(pox133b_csc.label, {'CSC9.ncs', 'CSC10.ncs', 'CSC12.ncs', 'CSC14.ncs' 'CSC15.ncs' 'CSC16.ncs'}));
            all_data.Pox133b.(['sess_' sess]).csc = MS_select_tsd(pox133b_csc, idx); 
            % all_data.Pox133b.(['sess_' sess]).csc.label = {'Sub_1', 'Sub_2', 'REF', 'CA1_1', 'CA1_2', 'CA1_3'};
            all_data.Pox133b.(['sess_' sess]).csc.ref = 3;
            all_data.Pox133b.(['sess_' sess]).csc.sub = 2;


            % pox133b
            idx = find(contains(pox133c_csc.label, {'CSC17.ncs', 'CSC18.ncs', 'CSC21.ncs', 'CSC22.ncs', 'CSC23.ncs', 'CSC24.ncs'}));
            all_data.Pox133c.(['sess_' sess]).csc = MS_select_tsd(pox133c_csc, idx); 
            all_data.Pox133c.(['sess_' sess]).csc.label = {'Sub_1', 'Sub_2', 'CA1_1', 'CA1_2', 'CA1_3', 'CA1_4'};
            all_data.Pox133c.(['sess_' sess]).csc.ref = [];
            all_data.Pox133c.(['sess_' sess]).csc.ca1 = 3;
            all_data.Pox133c.(['sess_' sess]).csc.sub = 2; 
        else
            all_data{ii}.cohort = 'KO';
        end
    end



%% plot a session

this_sess = all_data.Pox133c.sess_2026_12_08_LT;


figure(100+ii)
clf

ref = this_sess.csc.ref ;

subplot(2,4,1:4)
hold on

this_sess.csc_ref  = this_sess.csc;

% if ~isempty(ref)
%     this_sess.csc_ref.data = this_sess.csc_ref.data - this_sess.csc.data(ref,:);
% end

for ii = 1:size(this_sess.csc.data,1)


    plot(this_sess.csc.tvec - this_sess.csc.tvec(1), (this_sess.csc_ref.data(ii,:))*400+ii);
    % plot(this_sess.tvec - this_sess.tvec(1), (this_sess.data(ii,:) )*400+ii);

    lab{ii} = this_sess.csc.label{ii};
    y_t(ii) = median(this_sess.csc.data(ii,:)*400+ii);


end
set(gca, 'YTick', y_t, 'YTickLabel', lab)

ylim([0 size(this_sess.csc.data,1)+1])


% subplot(2,4,5)
%
%
% pow.theta = bandpower(this_sess.csc(2,:), 2000, [6 10])./ bandpower(lfp.pre_rem_lfp(2,:), 2000, [1 4]);
% pre_sws_td_s(ii) = bandpower(lfp.pre_sws_lfp(2,:), 2000, [6 10])./ bandpower(lfp.pre_sws_lfp(2,:), 2000, [1 4]);
% post_rem_td_s(ii) = bandpower(lfp.post_rem_lfp(2,:), 2000, [6 10])./ bandpower(lfp.post_rem_lfp(2,:), 2000, [1 4]);
% post_sws_td_s(ii) = bandpower(lfp.post_sws_lfp(2,:), 2000, [6 10])./ bandpower(lfp.post_sws_lfp(2,:), 2000, [1 4]);
%



%% loop over subjects and sessions

subjects  = fieldnames(all_data);

for iS = 1:subjects

    sess = fieldnames(all_data.(subjects{iS}));


    for ii = 1:length(sess)


        theta_csc = FilterLFP()





        %% try grabbing some SWR


