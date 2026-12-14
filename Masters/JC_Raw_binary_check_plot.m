% Master_JC_Raw_examples

% check a session


cd('C:\Users\ecar\Williams Lab Dropbox\Eric Carmichael\JisooProject2020\2020_Results_aftercutting\Across_episodes\Inter\PV1069\7_12_2019_PV1069_LTD5')

load('all_RawTraces_post_REM.mat')
load("all_binary_post_REM.mat")
load("ms_trk.mat")






%% sample plots

figure(1010)
clf
hold on

cells = [50 100 150 200 250]+200;

for ii = 1:length(cells)

    figure(ii)
    hold on
    plot(1:length(ms_trk.RawTraces(:,ii)), (ms_trk.detrendRaw(:,cells(ii))*2)+ii, 'Color','b')
    plot(1:length(ms.RawTraces(:,ii)), (ms.detrendRaw(:,cells(ii))*2)+ii, 'Color','c')

    plot(1:length(ms_trk.RawTraces(:,cells(ii))), (ms_trk.Binary(:,cells(ii))/2)+ii)

    plot((1:length(all_detrendRaw_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [(all_binary_post_REM(:,cells(ii))/2)+ii])
    plot((1:length(all_detrendRaw_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [all_detrendRaw_post_REM(:,cells(ii))*2]+ii)
    % plot((1:length(all_detrendRaw_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [all_detrendRaw_post_REM_og(:,cells(ii))*2]+ii, '--')
    plot((1:length(all_detrendRaw_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [all_RawTraces_post_REM(:,cells(ii))*2]+ii)

end

%% check vs deconv

figure(1010)
clf
hold on

% cells = [50 100 150 200 250]+100;
cells = sort(A_out{iA}{1}.info.S_neurons);
cells = cells(50:55);
for ii = 1:length(cells)

    % figure(ii)

    plot(1:length(ms_trk.RawTraces(:,ii)), (ms_trk.detrendRaw(:,cells(ii))*2)+ii, 'Color','b')

    plot(1:length(ms_trk.RawTraces(:,cells(ii))), (ms_trk.Binary(:,cells(ii))/2)+ii, 'r')

    plot((1:length(all_RawTraces_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [(all_binary_post_REM(:,cells(ii))/2)+ii], 'r')

    plot((1:length(all_RawTraces_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [all_detrendRaw_post_REM(:,cells(ii))*2]+ii, 'b')

    plot(1:length(data_deconv.trk.denoise(:,ii)), (data_deconv.trk.denoise(:,cells(ii))*2)+ii, 'Color','c')
    plot(1:length(data_deconv.trk.deconv(:,ii)), (data_deconv.trk.deconv(:,cells(ii))*2)+ii, 'Color','g')


    plot((1:length(data_deconv.post_REM.denoise(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [data_deconv.post_REM.denoise(:,cells(ii))*2]+ii, 'color', 'c')

    plot((1:length(data_deconv.post_REM.deconv(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [data_deconv.post_REM.deconv(:,cells(ii))*2]+ii,  'color', 'g')

end

vline(length(ms_trk.RawTraces(:,ii)))


%% recompute the binarized signal using on the REM data


% get the duration of each binary
lengths = cell(size(ms_seg.Binary,2),1); all_lengths = []; 
for ii  =1:size(ms_seg.Binary,2)
    mask = ms_seg.Binary(:,ii) >0; 
    edges = diff([false, mask(:).', false]);
    starts = find(edges == 1);
    ends   = find(edges == -1) - 1;
    lengths{ii} = ends - starts + 1;
    all_lengths = [all_lengths, lengths{ii}]; 

    rm_idx{ii} = []; 
    for kk = 1:length(lengths{ii})
        if lengths{ii}(kk) < 5
        rm_idx{ii} = [rm_idx{ii} starts(kk):ends(kk)]; 
        end
    end
    ms_seg.Binary_clean(rm_idx{ii},ii) = 0; 
end


%% plot a check

% figure(1011)
% clf
% hold on
cells = [50 100 150 200 250]+100;

for ii = 1:length(cells)

    figure(ii); hold on
    plot(ms_seg.time/1000, ms_seg.detrendRaw(:,cells(ii)), 'k')
    plot(ms_seg.time/1000, ms_seg.RawTraces(:,cells(ii)), 'g')


            plot(ms_seg.time/1000, (ms_seg.Binary(:,cells(ii))/10)-.2, 'r')
            plot(ms_seg.time/1000, (ms_seg.Binary_clean(:,cells(ii))/10)-.2, 'b')

end


%% 

ms_seg