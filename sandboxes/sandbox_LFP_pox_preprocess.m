%% sandbox_LFP_pox_preprocess


data_dir = 'C:\Users\ecar\Williams Lab Dropbox\Williams Lab Team Folder\Eric\PoxR1\LFP'; 


%% loop over sessions

sess_list = dir([data_dir filesep 'Pox*']); 

for ii = 1:length(sess_list)

    cfg_csc.desired_sampling_frequency = 2000; 
    cd([sess_list(ii).folder filesep sess_list(ii).name])
    this_csc = MS_LoadCSC(cfg_csc);


    parts = strsplit(sess_list(ii).name, '_'); 
    sub = parts{1};
    sess = sess_list(ii).name(length(parts{1})+2:end);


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


        % chop the LT sessions. 
        if contains(sess, 'LT')
            

        end

    else
        all_data{ii}.cohort = 'KO';
    end
end


%% plot a session

this_sess = all_data.Pox133a.sess_2026_11_25; 


figure(100+ii)
clf

ref = this_sess.csc.ref ;

subplot(2,4,1:4)
hold on

this_sess.csc_ref  = this_sess.csc; 

if ~isempty(ref)
this_sess.csc_ref.data = this_sess.csc_ref.data - this_sess.csc.data(ref,:); 
end

for ii = 1:size(this_sess.csc.data,1)
        

        plot(this_sess.csc.tvec - this_sess.csc.tvec(1), (this_sess.csc_ref.data(ii,:))*400+ii);
        % plot(this_sess.tvec - this_sess.tvec(1), (this_sess.data(ii,:) )*400+ii);

        lab{ii} = this_sess.csc.label{ii};
        y_t(ii) = median(this_sess.csc.data(ii,:)*400+ii);


end
set(gca, 'YTick', y_t, 'YTickLabel', lab)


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


