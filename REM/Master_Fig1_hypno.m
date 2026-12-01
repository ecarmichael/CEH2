%% Master_Fig1_hypno_summary


% collects all of the hypnograms and computes basic stats and summary
% plots;

hypno_dir = '/Users/ecar/Williams Lab Dropbox/Eric Carmichael/JisooProject2020/2020_Results_aftercutting/Across_episodes/Inter';

inter_dir = '/Users/ecar/Williams Lab Dropbox/Eric Carmichael/Comp_Can_inter/Hypno/LFP_data'; 

if ispc
    fig_dir = 'C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter\PC9\checks';
else
    fig_dir = '/Users/ecar/Williams Lab Dropbox/Eric Carmichael/Comp_Can_inter/PC9/checks';
end

if ~exist(inter_dir, "dir"); mkdir(inter_dir); end
%% copy all of the hypnograms (only need to run once)
% 
% filelist = dir(fullfile(hypno_dir, ['**' filesep '*Hypno.mat*']));  %get list of files and folders in any subfolder
% filelist = filelist(~[filelist.isdir]);  %remove folders from list
% 
% % remove pREM
% rm_idx = []; 
% for ii = length(filelist):-1:1
%     if contains(filelist(ii).folder, 'pREM')
%         rm_idx(ii) = 1;
%     else
%         rm_idx(ii) = 0;
%     end
% end
% 
% filelist(logical(rm_idx)) = []; 
% 
% % copy the hypno but named after the session. 
% 
% for ii  = 1:length(filelist)
%     pv_idx = strfind(lower(filelist(ii).folder), 'pv'); 
%     s_name = filelist(ii).folder(pv_idx(end):end); 
% 
%     copyfile([filelist(ii).folder filesep filelist(ii).name], [inter_dir filesep 'Hypno_' upper(s_name) '.mat'])
% 
% 
% end
%%%%%%%%%%%%%%%%
%% Load each hypno and grab all the data


cd(inter_dir)
h_list = dir('Hypno*'); 
all_hypno_ratio = [];  
all_hypno_time = [];

for ii = length(h_list):-1:1
    load(h_list(ii).name)
    Hypno = out.hypno; 
    Hypno.data = Hypno.data'; % flip to be in tsd format. 
    t_dur = Hypno.tvec(end) - Hypno.tvec(1); 
    w = sum(Hypno.data == 1);
    sws = sum(Hypno.data == 2);
    rem = sum(Hypno.data == 3);
    q = sum(Hypno.data == 4);
    t = sum(Hypno.data == 5); 

    % whole sleep
    all_hypno_ratio(ii,:) = [w, sws, rem, q, t]./length(Hypno.data); 
    all_hypno_time(ii,:)  = all_hypno_ratio(ii,:).*(t_dur/60); 

    % split into pre and post
    [split_h,split_idx] = findpeaks(diff(Hypno.tvec), 'MinPeakHeight', 5); 
    if length(split_idx) > 1
        [~, split_max] = max(split_h);
        split_idx = split_idx(split_max); 
    end
    split_idx = split_idx+1; 

    % pre
    this_idx = 1:split_idx; 
    t_dur = Hypno.tvec(split_idx) - Hypno.tvec(1); 
    w = sum(Hypno.data(this_idx) == 1);
    sws = sum(Hypno.data(this_idx) == 2);
    rem = sum(Hypno.data(this_idx) == 3);
    q = sum(Hypno.data(this_idx) == 4);
    t = sum(Hypno.data(this_idx) == 5); 

    all_hypno_ratio_pre(ii,:) = [w, sws, rem, q, t]./length(Hypno.data); 
    all_hypno_time_pre(ii,:)  = all_hypno_ratio_pre(ii,:).*(t_dur/60); 

    %Post
    this_idx = split_idx+1:length(Hypno.tvec); 
    t_dur = Hypno.tvec(end) - Hypno.tvec(split_idx+1); 
    w = sum(Hypno.data(this_idx) == 1);
    sws = sum(Hypno.data(this_idx) == 2);
    rem = sum(Hypno.data(this_idx) == 3);
    q = sum(Hypno.data(this_idx) == 4);
    t = sum(Hypno.data(this_idx) == 5); 

    all_hypno_ratio_post(ii,:) = [w, sws, rem, q, t]./length(Hypno.data); 
    all_hypno_time_post(ii,:)  = all_hypno_ratio_post(ii,:).*(t_dur/60); 

    parts = strsplit(h_list(ii).name, '_'); 
    all_hypno_sess{ii} = parts{end}(1:end-4); 
    all_hypno_sub{ii} = parts{end-1}; 
clear Hypno  

end

%% split into session types
s_type = unique(all_hypno_sess); 

for ii = length(s_type):-1:1
    this_idx = contains(all_hypno_sess, s_type{ii}); 

    sess_rem_time{ii} = all_hypno_time(this_idx,3)'; 
    sess_rem_ratio{ii} = all_hypno_ratio(this_idx,3)'; 
    sess_sws_time{ii} = all_hypno_time(this_idx,2)'; 
    sess_sws_ratio{ii} = all_hypno_ratio(this_idx,2)'; 
    sess_wake_time{ii} = all_hypno_time(this_idx,1)'; 
    sess_wake_ratio{ii} = all_hypno_ratio(this_idx,1)'; 

    % pre
    sess_rem_time_pre{ii} = all_hypno_time_pre(this_idx,3)'; 
    sess_rem_ratio_pre{ii} = all_hypno_ratio_pre(this_idx,3)'; 
    sess_sws_time_pre{ii} = all_hypno_time_pre(this_idx,2)'; 
    sess_sws_ratio_pre{ii} = all_hypno_ratio_pre(this_idx,2)'; 
    sess_wake_time_pre{ii} = all_hypno_time_pre(this_idx,1)'; 
    sess_wake_ratio_pre{ii} = all_hypno_ratio_pre(this_idx,1)'; 

    % post
    sess_rem_time_post{ii} = all_hypno_time_post(this_idx,3)'; 
    sess_rem_ratio_post{ii} = all_hypno_ratio_post(this_idx,3)'; 
    sess_sws_time_post{ii} = all_hypno_time_post(this_idx,2)'; 
    sess_sws_ratio_post{ii} = all_hypno_ratio_post(this_idx,2)'; 
    sess_wake_time_post{ii} = all_hypno_time_post(this_idx,1)'; 
    sess_wake_ratio_post{ii} = all_hypno_ratio_post(this_idx,1)'; 

end

%% long format

tbl_long = table(categorical([all_hypno_sess all_hypno_sess]'), categorical([all_hypno_sub all_hypno_sub]'),categorical([zeros(size(all_hypno_ratio_pre,1),1); ones(size(all_hypno_ratio_pre,1),1)]),...
    [all_hypno_ratio_pre(:,3); all_hypno_ratio_post(:,3)], [all_hypno_time_pre(:,3);all_hypno_time_post(:,3)],...
    [all_hypno_ratio_pre(:,2); all_hypno_ratio_post(:,2)], [all_hypno_time_pre(:,2);all_hypno_time_post(:,2)],...
    [all_hypno_ratio_pre(:,1); all_hypno_ratio_post(:,1)], [all_hypno_time_pre(:,1);all_hypno_time_post(:,1)],...
    'VariableNames',{'sess', 'sub', 'prepost', 'REM' 'REM_time', 'SWS', 'SWS_time', 'Wake', 'Wake_time'}); 

%%  plots and stats
if exist([fig_dir filesep 'fig1_hypno_ext_stats.txt'], "file")
    delete([fig_dir filesep 'fig1_hypno_ext_stats.txt'])
end

diary([fig_dir filesep 'fig1_hypno_ext_stats.txt'])
f_pos = [1 6 6.25 3.4]; 
figure(102)
clf
set(gcf,'Units','inch','OuterPosition',f_pos);


subplot(2,4,1); cla
fprintf('<strong>Hypno Ratio</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(all_hypno_ratio(:,1)*100,all_hypno_ratio(:,3)*100,all_hypno_ratio(:,2)*100,[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'ranova', 1:3,{'wake', 'REM', 'SWS'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean % of time in sleep state')
set(gca, 'xticklabel', {'wake', 'REM', 'SWS'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)


% time
subplot(2,4,5); cla
fprintf('<strong>Hypno Time</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(all_hypno_time(:,1),all_hypno_time(:,3),all_hypno_time(:,2),[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'ranova', 1:3,{'wake', 'REM', 'SWS'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean time in sleep state')
set(gca, 'xticklabel', {'wake', 'REM', 'SWS'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)


% get the times per session time

% SWS
grp_data = [sess_sws_ratio{4}*100,sess_sws_ratio{5}*100,sess_sws_ratio{1}*100]; 
grp_idx = [ones(size(sess_sws_ratio{4})),ones(size(sess_sws_ratio{5}))+1, ones(size(sess_sws_ratio{1}))+2]; 
grps = unique(grp_idx); 

d_mat = NaN(length(grps), max([sum(grp_idx==1), sum(grp_idx==2), sum(grp_idx==3)]));

    d_mat(1,1:sum(grp_idx==1)) = grp_data(grp_idx == grps(1));
    d_mat(2,1:sum(grp_idx==2)) = grp_data(grp_idx == grps(2));
    d_mat(3,1:sum(grp_idx==3)) = grp_data(grp_idx == grps(3));


subplot(2,4,2); cla
fprintf('<strong>Sess SWS Ratio</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(d_mat(1,:),d_mat(2,:), d_mat(3,:),[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'anova1', 1:3,{'Nov', 'Fam', 'Anx'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean %SWS')
set(gca, 'xticklabel', {'Nov', 'Fam', 'Anx'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)


grp_data = [sess_sws_time{4},sess_sws_time{5},sess_sws_time{1}]; 
grp_idx = [ones(size(sess_sws_time{4})),ones(size(sess_sws_time{5}))+1, ones(size(sess_sws_time{1}))+2]; 
grps = unique(grp_idx); 

d_mat = NaN(length(grps), max([sum(grp_idx==1), sum(grp_idx==2), sum(grp_idx==3)]));
    d_mat(1,1:sum(grp_idx==1)) = grp_data(grp_idx == grps(1));
    d_mat(2,1:sum(grp_idx==2)) = grp_data(grp_idx == grps(2));
    d_mat(3,1:sum(grp_idx==3)) = grp_data(grp_idx == grps(3));

subplot(2,4,6); cla
fprintf('<strong>Sess SWS Time</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(d_mat(1,:),d_mat(2,:), d_mat(3,:),[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'anova1', 1:3,{'Nov', 'Fam', 'Anx'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean time in SWS (min)')
set(gca, 'xticklabel', {'Nov', 'Fam', 'Anx'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)




% REM  
grp_data = [sess_rem_ratio{4}*100,sess_rem_ratio{5}*100,sess_rem_ratio{1}*100]; 
grp_idx = [ones(size(sess_rem_ratio{4})),ones(size(sess_rem_ratio{5}))+1, ones(size(sess_rem_ratio{1}))+2]; 
grps = unique(grp_idx); 

d_mat = NaN(length(grps), max([sum(grp_idx==1), sum(grp_idx==2), sum(grp_idx==3)]));

    d_mat(1,1:sum(grp_idx==1)) = grp_data(grp_idx == grps(1));
    d_mat(2,1:sum(grp_idx==2)) = grp_data(grp_idx == grps(2));
    d_mat(3,1:sum(grp_idx==3)) = grp_data(grp_idx == grps(3));


subplot(2,4,3); cla
fprintf('<strong>Hypno REM Ratio</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(d_mat(1,:),d_mat(2,:), d_mat(3,:),[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'anova1', 1:3,{'Nov', 'Fam', 'Anx'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean %REM')
set(gca, 'xticklabel', {'Nov', 'Fam', 'Anx'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)



grp_data = [sess_rem_time{4},sess_rem_time{5},sess_rem_time{1}]; 
grp_idx = [ones(size(sess_rem_time{4})),ones(size(sess_rem_time{5}))+1, ones(size(sess_rem_time{1}))+2]; 
grps = unique(grp_idx); 

d_mat = NaN(length(grps), max([sum(grp_idx==1), sum(grp_idx==2), sum(grp_idx==3)]));

    d_mat(1,1:sum(grp_idx==1)) = grp_data(grp_idx == grps(1));
    d_mat(2,1:sum(grp_idx==2)) = grp_data(grp_idx == grps(2));
    d_mat(3,1:sum(grp_idx==3)) = grp_data(grp_idx == grps(3));


subplot(2,4,7); cla
fprintf('<strong>Sess REM Time</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(d_mat(1,:),d_mat(2,:), d_mat(3,:),[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'anova1', 1:3,{'Nov', 'Fam', 'Anx'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean time in REM (min)')
set(gca, 'xticklabel', {'Nov', 'Fam', 'Anx'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)


% wake  
grp_data = [sess_wake_ratio{4}*100,sess_wake_ratio{5}*100,sess_wake_ratio{1}*100]; 
grp_idx = [ones(size(sess_wake_ratio{4})),ones(size(sess_wake_ratio{5}))+1, ones(size(sess_wake_ratio{1}))+2]; 
grps = unique(grp_idx); 

d_mat = NaN(length(grps), max([sum(grp_idx==1), sum(grp_idx==2), sum(grp_idx==3)]));

    d_mat(1,1:sum(grp_idx==1)) = grp_data(grp_idx == grps(1));
    d_mat(2,1:sum(grp_idx==2)) = grp_data(grp_idx == grps(2));
    d_mat(3,1:sum(grp_idx==3)) = grp_data(grp_idx == grps(3));


subplot(2,4,4); cla
fprintf('<strong>Sess Wake Ratio</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(d_mat(1,:),d_mat(2,:), d_mat(3,:),[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'anova1', 1:3,{'Nov', 'Fam', 'Anx'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean %Wake')
set(gca, 'xticklabel', {'Nov', 'Fam', 'Anx'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)



grp_data = [sess_wake_time{4},sess_wake_time{5},sess_wake_time{1}]; 
grp_idx = [ones(size(sess_wake_time{4})),ones(size(sess_wake_time{5}))+1, ones(size(sess_wake_time{1}))+2]; 
grps = unique(grp_idx); 

d_mat = NaN(length(grps), max([sum(grp_idx==1), sum(grp_idx==2), sum(grp_idx==3)]));

    d_mat(1,1:sum(grp_idx==1)) = grp_data(grp_idx == grps(1));
    d_mat(2,1:sum(grp_idx==2)) = grp_data(grp_idx == grps(2));
    d_mat(3,1:sum(grp_idx==3)) = grp_data(grp_idx == grps(3));


subplot(2,4,8); cla
fprintf('<strong>Sess wake Time</strong>: \n')
[h, eb, sc, p, stats] = MS_bar_w_err3(d_mat(1,:),d_mat(2,:), d_mat(3,:),[ hex2rgb('#808080'); hex2rgb('#437F97'); hex2rgb('#849323')] , 1, 'anova1', 1:3,{'Nov', 'Fam', 'Anx'});
eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 

xlim([.5 3.5])
ylabel('Mean time in Wake (min)')
set(gca, 'xticklabel', {'Nov', 'Fam', 'Anx'}, 'XTickLabelRotation', 0, 'fontsize', 7);

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2)

% save
print("-bestfit",[fig_dir filesep 'fig1_hypno_ext'], '-dpdf', "-vector")
diary off


%% two way pre post

% ratio
REM_ratio_data = [sess_rem_ratio_pre{4},sess_rem_ratio_pre{5},sess_rem_ratio_pre{1},...
    sess_rem_ratio_post{4},sess_rem_ratio_post{5},sess_rem_ratio_post{1}]; 

SWS_ratio_data = [sess_sws_ratio_pre{4},sess_sws_ratio_pre{5},sess_sws_ratio_pre{1},...
    sess_sws_ratio_post{4},sess_sws_ratio_post{5},sess_sws_ratio_post{1}]; 

Wake_ratio_data = [sess_wake_ratio_pre{4},sess_wake_ratio_pre{5},sess_wake_ratio_pre{1},...
    sess_wake_ratio_post{4},sess_wake_ratio_post{5},sess_wake_ratio_post{1}]; 

%time
REM_time_data = [sess_rem_time_pre{4},sess_rem_time_pre{5},sess_rem_time_pre{1},...
    sess_rem_time_post{4},sess_rem_time_post{5},sess_rem_time_post{1}]; 

SWS_time_data = [sess_sws_time_pre{4},sess_sws_time_pre{5},sess_sws_time_pre{1},...
    sess_sws_time_post{4},sess_sws_time_post{5},sess_sws_time_post{1}]; 

Wake_time_data = [sess_wake_time_pre{4},sess_wake_time_pre{5},sess_wake_time_pre{1},...
    sess_wake_time_post{4},sess_wake_time_post{5},sess_wake_time_post{1}]; 


grp_idx = [ones(size(sess_rem_ratio_pre{4})),ones(size(sess_rem_ratio_pre{5}))+1, ones(size(sess_rem_ratio_pre{1}))+2,...
    ones(size(sess_rem_ratio_post{4})),ones(size(sess_rem_ratio_post{5}))+1, ones(size(sess_rem_ratio_post{1}))+2]; 
pre_post = [zeros(size([sess_rem_ratio_pre{4},sess_rem_ratio_pre{5},sess_rem_ratio_pre{1}])), ...
    ones(size([sess_rem_ratio_post{4},sess_rem_ratio_post{5},sess_rem_ratio_post{1}]))]; 
subject = []
grps = unique(grp_idx); 


% plot for comparison


figure(105); clf
hold on
[h, eb, sc, p, stats] = MS_bar_w_err(sess_rem_ratio_pre{4}*100, sess_rem_ratio_post{4}*100,[ hex2rgb('#808080'); hex2rgb('#333333')] , 1, 'ttest', [1 2]);
[h, eb, sc, p, stats] = MS_bar_w_err(sess_rem_ratio_pre{5}*100, sess_rem_ratio_post{5}*100,[ hex2rgb('#437F97'); hex2rgb('#333333')] , 1, 'ttest', [4 5]);
[h, eb, sc, p, stats] = MS_bar_w_err(sess_rem_ratio_pre{1}*100, sess_rem_ratio_post{1}*100,[ hex2rgb('#849323'); hex2rgb('#333333')] , 1, 'ttest', [7 8]);
ylim([0 5])

% eb.LineWidth = .5; %eb.Color = 'k'; eb.LineStyle = "--"; 
% h.LineWidth = .8; h.EdgeColor = "none";
% sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; 
% sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#437F97'); sc{3}.MarkerFaceColor = hex2rgb('#849323'); 
% sc{1}.MarkerEdgeColor = hex2rgb('#333333'); sc{2}.MarkerEdgeColor = hex2rgb('#333333'); sc{3}.MarkerEdgeColor = hex2rgb('#333333'); 
% 
% xlim([.5 3.5])
% ylabel('Mean %Wake')
% set(gca, 'xticklabel', {'Nov', 'Fam', 'Anx'}, 'XTickLabelRotation', 0, 'fontsize', 7);




% d_mat = NaN(length(grps), max([sum(grp_idx==1), sum(grp_idx==2), sum(grp_idx==3)]));
% 
%     d_mat(1,1:sum(grp_idx==1)) = grp_data(grp_idx == grps(1));
%     d_mat(2,1:sum(grp_idx==2)) = grp_data(grp_idx == grps(2));
%     d_mat(3,1:sum(grp_idx==3)) = grp_data(grp_idx == grps(3));
% 

    tbl = table(categorical(grp_idx)', categorical(pre_post)', (REM_ratio_data*100)',REM_time_data',...
        (SWS_ratio_data*100)',SWS_time_data',(Wake_ratio_data*100)',Wake_time_data',...
        'VariableNames',{'Sess', 'Prepost', 'REM', 'REM time', 'SWS', 'SWS time', 'Wake', 'Wake time'}); 


    % fitlm
    mdl = fitlme(tbl, 'REM ~ Sess * Prepost')


% % Prepare pre/post data for two-way analysis
% prePostData = [pre_data(:); post_data(:)];
% conditionGroup = [repmat("Pre", numel(pre_data), 1); repmat("Post", numel(post_data), 1)];
% [p, tbl, stats] = anovan(prePostData, {conditionGroup, groupLabels}, ...
%     'model', 'interaction', 'varnames', {'Time', 'Group'});