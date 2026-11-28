%% sandbox_POX_LFP_Master

data_dir = '/Users/ecar/Williams Lab Dropbox/Williams Lab Team Folder/Eric/PoxR1/LFP'; 


%% loop over sessions and extract the signals. 


sess_list=  dir([data_dir filesep '*Pox*']); 

for ii = 1:length(sess_list)

    cd([sess_list(ii).folder filesep sess_list(ii).name])
    cfg.desired_sampling_frequency = 2000; 
    this_csc = MS_LoadCSC(cfg);

    parts = strsplit(sess_list(ii).name, '_'); 
    sub = parts{1}; 
    sess = sess_list(ii).name(length(sub)+2:end); 

    all_data{ii}.sub = sub; 
    all_data{ii}.sess = sess; 
    all_data{ii}.csc = this_csc; 



end