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


    plot(1:length(ms_trk.RawTraces(:,ii)), (ms_trk.RawTraces(:,cells(ii))*2)+ii, 'Color','b')

    plot(1:length(ms_trk.RawTraces(:,cells(ii))), (ms_trk.Binary(:,cells(ii))/2)+ii)

    plot((1:length(all_RawTraces_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [(all_binary_post_REM(:,cells(ii))/2)+ii])

    plot((1:length(all_RawTraces_post_REM(:,cells(ii))))+length(ms_trk.RawTraces(:,cells(ii))), [all_RawTraces_post_REM(:,cells(ii))*2]+ii)

end