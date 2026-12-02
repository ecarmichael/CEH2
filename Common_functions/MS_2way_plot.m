function [hb, eb, sc, p, stats_out] =  MS_2way_plot(tbl_in, formula, color, x_vals, box_chart)
%% MS_2way_plot:
%
%
%
%    Inputs:
%    -
%
%
%
%    Outputs:
%    -
%
%
%
%
% EC 2026-12-01   initial version
%
if nargin < 3

    x_vals = [1 2 4 5]; % where to put the plot. useful for putting multiple together.
    color = MS_linspecer(2);
    box_chart = 0;

elseif nargin < 4
    x_vals = [1 2 3]; % where to put the plot. useful for putting multiple together.
    box_chart = 0;
elseif nargin < 5
    box_chart = 0;
end

%% split the data

parts = regexp(formula, '\w+', 'match');
data = [];
for ii = length(parts):-1:1
    data{ii} = tbl_in.(parts{ii});
end

y_data = data{1};
fact1 = data{2};
fact2 = data{3};

f_val = unique(fact1);
fact1_idx = ismember(data{2}, f_val(1));
fact2_idx = ismember(data{2}, f_val(2));

f_val = unique(fact2);
facta_idx = ismember(data{3}, f_val(1));
factb_idx = ismember(data{3}, f_val(2));

if box_chart
    b = boxchart(tbl_in.(parts{2}), tbl_in.(parts{1}), 'GroupByColor',tbl_in.(parts{3}),'Notch','on', 'JitterOutliers','on', 'MarkerStyle','.', 'MarkerSize',10);
end


%% split groups for traditional plots.
data_a = tbl_in.(parts{1})(fact1_idx & facta_idx);
data_b = tbl_in.(parts{1})(fact1_idx & factb_idx);
data_c = tbl_in.(parts{1})(fact2_idx & facta_idx);
data_d = tbl_in.(parts{1})(fact2_idx & factb_idx);



means = [mean(tbl_in.(parts{1})(fact1_idx & facta_idx), 'omitmissing'),...
    mean(tbl_in.(parts{1})(fact1_idx & factb_idx), 'omitmissing'),...
    mean(tbl_in.(parts{1})(fact2_idx & facta_idx), 'omitmissing'),...
    mean(tbl_in.(parts{1})(fact2_idx & factb_idx), 'omitmissing')];

%% plot the data
if ~box_chart
    hold on
    hb = bar(x_vals(1:2), [mean(data_a, 'omitnan'), mean(data_b, 'omitnan')]', 'FaceColor','flat', 'EdgeColor','flat');
    hb.CData(1,:) = color(1,:);
    hb.CData(2,:) = color(2,:);

    hb2 = bar(x_vals(3), mean(data_c, 'omitnan'), 'FaceColor','none', 'EdgeColor',color(1,:), 'LineWidth',1);
    hb3 = bar(x_vals(4), mean(data_d, 'omitnan'), 'FaceColor','none', 'EdgeColor',color(2,:), 'LineWidth',1);


    % add the data 
    offsets_a = x_vals(1)+ sort(MS_randn_range(length(data_a), 1, -.1, .1));
    offsets_b = x_vals(2)+ sort(MS_randn_range(length(data_b), 1, -.1, .1));
    offsets_c = x_vals(3)+ sort(MS_randn_range(length(data_c), 1, -.1, .1));
    offsets_d = x_vals(4)+ sort(MS_randn_range(length(data_d), 1, -.1, .1));

    sc{1} = scatter(offsets_a, data_a,15, 'markerfacecolor', 'k', 'MarkerEdgeColor', 'none');
    sc{2} = scatter(offsets_b, data_b,15,  'markerfacecolor', 'k', 'MarkerEdgeColor', 'none');
    sc{3} = scatter(offsets_c, data_c,15,  'markerfacecolor', 'k', 'MarkerEdgeColor', 'none');
    sc{4} = scatter(offsets_d, data_d,15,  'markerfacecolor', 'k', 'MarkerEdgeColor', 'none');


    % errorbars
    eb = errorbar(x_vals, [mean(data_a, 'omitnan'), mean(data_b,'omitnan'), mean(data_c,'omitnan'), mean(data_d,'omitnan')], [MS_SEM(data_a) ,MS_SEM(data_b), MS_SEM(data_c),MS_SEM(data_d)], -[MS_SEM(data_a) ,MS_SEM(data_b),MS_SEM(data_c), MS_SEM(data_d)]);
    eb.LineStyle = 'none';
    eb.Color = [.2 .2 .2 .2];
    eb.LineWidth =1;
    eb(1).CapSize = eb(1).CapSize*2;

    % get the axes labels
    set(gca, 'XTick', [mean(x_vals(1:2)), mean(x_vals(3:4))], 'xticklabel', unique(fact1))
    legend(unique(fact2), 'box', 'off')
    ylabel(parts{1})
    title(strjoin(parts, ' x '))

end

%%

mdl = fitlm(tbl_in, formula);
fprintf('fitlm(all_tbl, %s);)\n', formula)
disp(mdl)

stats_out.an_mdl= anova(mdl, 'component');
[p, stats_out.a_tbl, stats_out.stats] = anovan(tbl_in.(parts{1}), {tbl_in.(parts{2}), tbl_in.(parts{3})},...
    'model', 'interaction', 'sstype', 1, 'varnames', {parts{2}, parts{3}}, 'display', 'off');

fprintf('R style using anova(mdl, ''component'')\n')
disp(stats_out.an_mdl)


% post hoc

if p(1) > 0.05; h =1; else h=0; end

[results, means] = multcompare(stats_out.stats,'Dimension', [1 2], 'display', 'off');
stats_out.stats.std = means(:,2);

stats_out.m_tbl =  array2table(results,"VariableNames", ...
    [parts{2},parts{3},"Lower Limit","A-B","Upper Limit","P-value"]);



% if results(2,end) < 0.05