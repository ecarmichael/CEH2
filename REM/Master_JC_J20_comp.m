%% Master_JC_J20_comp
% Loads the outputs from the REM and J20 cohorts for comparison


if strcmp(computer, 'GLNXA64')
    usr = char(java.lang.System.getProperty('user.name'));

    codebase_dir = ['/home/' usr '/Documents/Github/vandermeerlab/code-matlab/shared'];
    ca_dir = ['/home/' usr '/Documents/Github/CEH2'];
    oasis_dir = ['/home/' usr '/Documents/Github/OASIS_matlab'];
    code_dir = ['/home/' usr '/Documents/Github/Dos-Santos Assembly ICA/Dos-Santos Assembly ICA'];
    % RnR_dir = ['/home/' usr '/Documents/Github/RnR_methods'];
    % data_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Williams Lab Team Folder\Eric\Maze_Ca\inter\pv1254\2021_12_17_pv1254_MZD3' %C:\Users\ecarm\Dropbox (Williams Lab)\Williams Lab Team Folder\Eric\Maze_Ca\inter\pv1254\2021_12_17_pv1254_MZD3';
    main_dir = ['/home/' usr '/'];

elseif strcmp(computer, 'MACA64')

    codebase_dir = '/Users/ecar/Documents/Github/vandermeerlab/code-matlab/shared';
    ca_dir = '/Users/ecar/Documents/Github/CEH2';
    oasis_dir = '/Users/ecar/Documents/Github/OASIS_matlab';
    code_dir = '/Users/ecar/Williams Lab Dropbox/Eric Carmichael/Comp_Can_inter/Git_repos/Dos-Santos Assembly ICA';
    % RnR_dir = '//Users/ecar/Documents/Github/RnR_methods';
    % data_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Williams Lab Team Folder\Eric\Maze_Ca\inter\pv1254\2021_12_17_pv1254_MZD3' %C:\Users\ecarm\Dropbox (Williams Lab)\Williams Lab Team Folder\Eric\Maze_Ca\inter\pv1254\2021_12_17_pv1254_MZD3';
    main_dir = '/Users/ecar/';

else

    codebase_dir = 'C:\Users\ecar\Documents\GitHub\vandermeerlab\code-matlab\shared';
    ca_dir = 'C:\Users\ecar\Documents\GitHub\CEH2';
    oasis_dir = 'C:\Users\ecar\Documents\GitHub\OASIS_matlab';
    code_dir = 'C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter\Git_repos\Dos-Santos Assembly ICA';
    % RnR_dir = 'C:\Users\ecar\Documents\GitHub\RnR_methods';
    % data_dir = 'C:\Users\ecarm\Williams Lab Dropbox\Williams Lab Team Folder\Eric\Maze_Ca\inter\pv1254\2021_12_17_pv1254_MZD3' %C:\Users\ecarm\Dropbox (Williams Lab)\Williams Lab Team Folder\Eric\Maze_Ca\inter\pv1254\2021_12_17_pv1254_MZD3';
    main_dir = 'C:\Users\ecar\';
end

restoredefaultpath
c_d = cd;
% cd(oasis_dir)
% addpath(genpath(oasis_dir));
% oasis_setup

addpath(genpath(ca_dir));
addpath(genpath(codebase_dir))
% addpath(genpath(RnR_dir));
addpath(genpath(code_dir))

cd(c_d)

move_thresh  = 9;
bin_size = .5;

inter_dir = strrep([main_dir 'Williams Lab Dropbox\Eric Carmichael\Comp_Can_inter\PC9'], '\', filesep);
fig_dir = [inter_dir filesep 'checks'];

% colors
f_ord = [[253, 22, 26];[255, 179, 13]; [132, 147, 35];[67, 127, 151]; [0, 42, 95]]/255;

rng(123, "twister") % set RNG for reproducibility


%%

j_ord = [[236 78 32]; [18 130 162]]/255; 
Asmbly_tbl = readtable([fig_dir filesep 'Assembly_participation_tbl.csv']);

Asmbly_j20_tbl = readtable([fig_dir filesep 'J20_Assembly_participation_tbl.csv']);



%% load the combined csv
j_ord = [[236 78 32]; [18 130 162]]/255; 

Asmbly_tbl = readtable([fig_dir filesep 'asmbly_table_j20_comp.csv']);


Asmbly_tbl(isnan(Asmbly_tbl.Member) | isnan(Asmbly_tbl.NonMember),:) = [];
%%

j20_idx = ismember(Asmbly_tbl.j20, 'j20'); 


part_method ='sd';
f_pos = [1 6 6.25 3.4];
figure(9990)
clf
set(gcf,'Units','inch','OuterPosition',f_pos);
y_scale = 'linear'; y_lim = [0 2.5]; y_t = [0:.5:2]; y_lim2 = [0 3];


subplot(2,4,1); cla
fprintf('<strong>Post/Prediff participation members(%s): Nov Fam</strong>\n', part_method)
data1 = Asmbly_tbl.Member(Asmbly_tbl.n_idx == 1 & ~j20_idx);
data2 = Asmbly_tbl.Member(Asmbly_tbl.f_idx == 1 & ~j20_idx);

z1 = (mean(data1, 'omitmissing')-1)./(std(data1, 'omitmissing')/sqrt(length(data1))); p1 = 2 * normcdf(-abs(z1));
z2 = (mean(data2, 'omitmissing')-1)./(std(data2, 'omitmissing')/sqrt(length(data2))); p2 = 2 * normcdf(-abs(z2));
fprintf('Nov (z = %.2f, p = %.5f) Fam (z = %.2f, p = %.5f)\n', z1, p1, z2, p2)


[h, eb, sc] = MS_bar_w_err(data1, data2, [f_ord(2,:);f_ord(5,:)],1, 'ranksum', 1:2);
% [h, p, stats] = MS_rain_plot([data1, data2],[zeros(size(data1)), ones(size(data2))], [f_ord(2,:); hex2rgb('#808080')],'ttest2', 1:2, 'wiskers');
eb.LineWidth = 1; eb.CapSize = 6; %eb.Color = 'k'; eb.LineStyle = "--"; eb
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5;
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#808080');
sc{1}.MarkerEdgeColor = 'none'; sc{2}.MarkerEdgeColor = 'none';
xlim([0 3])

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*4, 'yscale', y_scale)
ylabel({'post-pre participation'; 'members'})
set(gca, 'xticklabel', {'Nov' 'Fam'}, 'XTickLabelRotation', 0, 'fontsize', 7, 'ytick', [0 .1 1 10]);
xlim([0.5 2.5])
yline(1, '--', 'color', hex2rgb('#808080'));
ylim(y_lim)
% set(gca, 'ytick', y_t);
y_t = get(gca, 'ytick');


subplot(2,4,5); cla
fprintf('<strong>Post/Prediff participation non-members(%s): Nov Fam</strong>\n', part_method)
data1 = Asmbly_tbl.NonMember(Asmbly_tbl.n_idx == 1 & ~j20_idx);
data2 = Asmbly_tbl.NonMember(Asmbly_tbl.f_idx == 1 & ~j20_idx);

z1 = (mean(data1, 'omitmissing')-1)./(std(data1, 'omitmissing')/sqrt(length(data1))); p1 = 2 * normcdf(-abs(z1));
z2 = (mean(data2, 'omitmissing')-1)./(std(data2, 'omitmissing')/sqrt(length(data2))); p2 = 2 * normcdf(-abs(z2));
fprintf('Nov (z = %.2f, p = %.5f) Fam (z = %.2f, p = %.5f)\n', z1, p1, z2, p2)


[h, eb, sc] = MS_bar_w_err(data1, data2, [f_ord(2,:);f_ord(5,:)],1, 'ranksum', 1:2);
% [h, p, stats] = MS_rain_plot([data1, data2],[zeros(size(data1)), ones(size(data2))], [f_ord(2,:); hex2rgb('#808080')],'ttest2', 1:2, 'wiskers');
eb.LineWidth = 1; eb.CapSize = 6; %eb.Color = 'k'; eb.LineStyle = "--"; eb
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5;
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#808080');
sc{1}.MarkerEdgeColor = 'none'; sc{2}.MarkerEdgeColor = 'none';
xlim([0 3])

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*4, 'yscale', y_scale)
ylabel({'post-pre participation'; 'non-members'})
set(gca, 'xticklabel', {'Nov' 'Fam'}, 'XTickLabelRotation', 0, 'fontsize', 7, 'ytick', [0 .1 1 10]);
xlim([0.5 2.5])
yline(1, '--', 'color', hex2rgb('#808080'));
ylim(y_lim)
% set(gca, 'ytick', y_t);
y_t = get(gca, 'ytick');


% J20  %%%%%%%%%%%%%%%
subplot(2,4,2); cla
fprintf('<strong>J20 Post/Prediff participation members(%s): Nov Fam</strong>\n', part_method)
data1 = Asmbly_tbl.Member(Asmbly_tbl.n_idx == 1 & j20_idx);
data2 = Asmbly_tbl.Member(Asmbly_tbl.f_idx == 1 & j20_idx);

z1 = (mean(data1, 'omitmissing')-1)./(std(data1, 'omitmissing')/sqrt(length(data1))); p1 = 2 * normcdf(-abs(z1));
z2 = (mean(data2, 'omitmissing')-1)./(std(data2, 'omitmissing')/sqrt(length(data2))); p2 = 2 * normcdf(-abs(z2));
fprintf('Nov (z = %.2f, p = %.5f) Fam (z = %.2f, p = %.5f)\n', z1, p1, z2, p2)


[h, eb, sc] = MS_bar_w_err(data1, data2, [j_ord(1,:);j_ord(2,:)],1, 'ranksum', 1:2);
% [h, p, stats] = MS_rain_plot([data1, data2],[zeros(size(data1)), ones(size(data2))], [f_ord(2,:); hex2rgb('#808080')],'ttest2', 1:2, 'wiskers');
eb.LineWidth = 1; eb.CapSize = 6; %eb.Color = 'k'; eb.LineStyle = "--"; eb
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5;
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#808080');
sc{1}.MarkerEdgeColor = 'none'; sc{2}.MarkerEdgeColor = 'none';
xlim([0 3])

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*4, 'yscale', y_scale)
ylabel({'post-pre participation'; 'members'})
set(gca, 'xticklabel', {'Nov' 'Fam'}, 'XTickLabelRotation', 0, 'fontsize', 7, 'ytick', [0 .1 1 10]);
xlim([0.5 2.5])
yline(1, '--', 'color', hex2rgb('#808080'));
ylim(y_lim)
% set(gca, 'ytick', y_t);
y_t = get(gca, 'ytick');

subplot(2,4,6); cla
fprintf('<strong>J20 Post/Prediff participation non-members(%s): Nov Fam</strong>\n', part_method)
data1 = Asmbly_tbl.NonMember(Asmbly_tbl.n_idx == 1 & j20_idx);
data2 = Asmbly_tbl.NonMember(Asmbly_tbl.f_idx == 1 & j20_idx);


z1 = (mean(data1, 'omitmissing')-1)./(std(data1, 'omitmissing')/sqrt(length(data1))); p1 = 2 * normcdf(-abs(z1));
z2 = (mean(data2, 'omitmissing')-1)./(std(data2, 'omitmissing')/sqrt(length(data2))); p2 = 2 * normcdf(-abs(z2));
fprintf('Nov (z = %.2f, p = %.5f) Fam (z = %.2f, p = %.5f)\n', z1, p1, z2, p2)

[h, eb, sc] = MS_bar_w_err(data1, data2, [j_ord(1,:);j_ord(2,:)],1, 'ranksum', 1:2);
% [h, p, stats] = MS_rain_plot([data1, data2],[zeros(size(data1)), ones(size(data2))], [f_ord(2,:); hex2rgb('#808080')],'ttest2', 1:2, 'wiskers');
eb.LineWidth = 1; eb.CapSize = 6; %eb.Color = 'k'; eb.LineStyle = "--"; eb
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5;
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#808080');
sc{1}.MarkerEdgeColor = 'none'; sc{2}.MarkerEdgeColor = 'none';
xlim([0 3])

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*4, 'yscale', y_scale)
ylabel({'post-pre participation'; 'non-members'})
set(gca, 'xticklabel', {'Nov' 'Fam'}, 'XTickLabelRotation', 0, 'fontsize', 7, 'ytick', [0 .1 1 10]);
xlim([0.5 2.5])
yline(1, '--', 'color', hex2rgb('#808080'));
ylim(y_lim)
% set(gca, 'ytick', y_t);
y_t = get(gca, 'ytick');



%%
% Asmbly_temp = Asmbly_tbl; 
% Asmbly_temp(Asmbly_temp.n_idx ~= 1  & Asmbly_temp.f_idx ~= 1,:) = []; 
% 
% all_tbl = [Asmbly_temp(:,1:4); Asmbly_j20_tbl(:,1:4)];
% all_tbl.j20  = categorical([repmat({'ctl'}, size(Asmbly_temp.Member)); repmat({'j20'}, size(Asmbly_j20_tbl.Member))]);
% % all_tbl.j20 = categorical([zeros(size(Asmbly_temp.Member)); ones(size(Asmbly_j20_tbl.Member))]);
% % all_tbl.j20(1:length(Asmbly_temp.Member)) = 'ctrl'; 
% % all_tbl.j20(length(Asmbly_temp.Member)+1:end) = 'j20'; 
% 
% all_tbl.sess = categorical(all_tbl.n_idx); 
% all_tbl.sess(all_tbl.n_idx ==1) = 'Nov'; 
% all_tbl.sess(all_tbl.f_idx == 1) = 'Fam'; 
% all_tbl.sess = removecats(all_tbl.sess); 
% 
% all_tbl(:,3:4) = []; 
% 
% % mdl = fitlm(all_tbl, 'Member ~ sess * j20');
% % fprtinf('fitlm(all_tbl, ''Member ~ sess * j20'');)\n')
% % disp(mdl)
% % 
% % an_mdl = anova(mdl, 'component');
% % fprtinf('R style using anova(mdl, ''component'')\n'
% % disp(an_mdl)
y_scale = 'linear'; 
subplot(2,4,3:4); cla
[h, eb, sc] = MS_2way_plot(Asmbly_tbl, 'Member ~ sess * j20',[f_ord(2,:); f_ord(5,:)],[1 2 3 4]);

eb.LineWidth = 1; eb.CapSize = 6; %eb.Color = 'k'; eb.LineStyle = "--"; eb
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; sc{4}.SizeData = 5;
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#808080');
sc{3}.MarkerFaceColor = hex2rgb('#808080'); sc{4}.MarkerFaceColor = hex2rgb('#808080');
sc{1}.MarkerEdgeColor = 'none'; sc{2}.MarkerEdgeColor = 'none';
sc{3}.MarkerEdgeColor = 'none'; sc{4}.MarkerEdgeColor = 'none';
xlim([0.5 10])
yline(1, '--', 'color', hex2rgb('#808080'));
set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2, 'yscale', y_scale)
% ylabel({'post-pre participation'; 'non-members'})
set(gca, 'fontsize', 7, 'ytick', [0:.5:2]);
ylim([0 2.5])


subplot(2,4,7:8); cla
[h, eb, sc] = MS_2way_plot(Asmbly_tbl, 'NonMember ~ sess * j20',[f_ord(2,:); f_ord(5,:)],[1 2 3 4]);

eb.LineWidth = 1; eb.CapSize = 6; %eb.Color = 'k'; eb.LineStyle = "--"; eb
h.LineWidth = .8; h.EdgeColor = "none";
sc{1}.SizeData = 5; sc{2}.SizeData = 5; sc{3}.SizeData = 5; sc{4}.SizeData = 5;
sc{1}.MarkerFaceColor = hex2rgb('#808080'); sc{2}.MarkerFaceColor = hex2rgb('#808080');
sc{3}.MarkerFaceColor = hex2rgb('#808080'); sc{4}.MarkerFaceColor = hex2rgb('#808080');
sc{1}.MarkerEdgeColor = 'none'; sc{2}.MarkerEdgeColor = 'none';
sc{3}.MarkerEdgeColor = 'none'; sc{4}.MarkerEdgeColor = 'none';
xlim([0.5 10])
yline(1, '--', 'color', hex2rgb('#808080'));

set(gca, 'Box', 'off', 'TickDir', 'out', 'TickLength',get(gca, 'TickLength')*2, 'yscale', y_scale)
% ylabel({'post-pre participation'; 'non-members'})
set(gca, 'fontsize', 7, 'ytick', [0:.5:2]);
ylim([0 2.5])

% f_pos = [1 6 6.25 3.4];
% set(gcf,'Units','inch','OuterPosition',f_pos);
% exportgraphics(gcf, [fig_dir filesep 'Assembly_participation_j20.pdf'], 'ContentType', 'vector');
% 
