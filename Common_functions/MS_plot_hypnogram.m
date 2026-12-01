function MS_plot_hypnogram(Hypno, time_fact, type)
%% MS_plot_hypnogram: plots a hypnogram in one of three wayes (see types below). 
% type: 'step_color' 3 stages [default]
%       'step_black' 3 stages [more classic look]
%       'flat_color' 1 level but with color.

states = {'wake', 'SWS', 'REM'};
if nargin < 2
    time_fact = 60*60;  % scale from seconds to hours.
    type = 'step_color';
elseif nargin < 3
    type = 'step_color';
end

% style type.
if strcmpi(type, 'step_black')
    c_ord = repmat([0 0 0],3,1);
elseif strcmpi(type, 'step_color')
    c_ord = MS_linspecer(3);
elseif strcmpi(type, 'flat_color')
    c_ord = MS_linspecer(3);
end
%% make a figure using the start and stop times of each sleep state in the Hypno.

figure(444); clf;
hold on;
xlim(([Hypno.tvec(1) Hypno.tvec(end)]-Hypno.tvec(1))/time_fact);
rectangle('Position',[0, 0,  ((Hypno.tvec(end)-Hypno.tvec(1)))/time_fact, 1], 'FaceColor',c_ord(1,:), 'EdgeColor','none')

for ii  = 2:length(states)
    this_iv = Hypno.cfg.(states{ii});

    for jj = 1:length(this_iv.tstart)

        if strcmpi(type, 'step_color')
            rectangle('Position',[(this_iv.tstart(jj) - Hypno.tvec(1))/time_fact, ii-1, ((this_iv.tend(jj)-Hypno.tvec(1))/time_fact) - ((this_iv.tstart(jj)-Hypno.tvec(1)))/time_fact, 1], 'FaceColor',c_ord(ii,:), 'EdgeColor',c_ord(ii,:))
            rectangle('Position',[(this_iv.tstart(jj) - Hypno.tvec(1))/time_fact, 0, ((this_iv.tend(jj)-Hypno.tvec(1))/time_fact) - ((this_iv.tstart(jj)-Hypno.tvec(1)))/time_fact, 1], 'FaceColor','none', 'EdgeColor','none')
        elseif strcmpi(type, 'step_black')
            rectangle('Position',[(this_iv.tstart(jj) - Hypno.tvec(1))/time_fact, 0, ((this_iv.tend(jj)-Hypno.tvec(1))/time_fact) - ((this_iv.tstart(jj)-Hypno.tvec(1)))/time_fact, ii], 'FaceColor',c_ord(ii,:), 'EdgeColor',c_ord(ii,:))
        elseif strcmpi(type, 'flat_color')
            rectangle('Position',[(this_iv.tstart(jj) - Hypno.tvec(1))/time_fact, 0, ((this_iv.tend(jj)-Hypno.tvec(1))/time_fact) - ((this_iv.tstart(jj)-Hypno.tvec(1)))/time_fact, 1], 'FaceColor',c_ord(ii,:), 'EdgeColor','none')
        end
    end

end

% axes control
if strcmpi(type, 'flat_color')
    ylim([0 1]);
else
    set(gca, 'YTick', 0.5:length(states)+.5, 'YTickLabel', states)
    ylim([0 length(states)])
end
xlabel('Time (hr)');
ylabel('Sleep state');