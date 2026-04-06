%% ============================================================
%  PCA Analysis of Neuronal Spike Density Functions (SDF)
%  ------------------------------------------------------------
%  This script processes single-unit spike data, computes
%  normalized SDFs, performs PCA, and visualizes trajectories
%  for auditory and frontal neuron populations.
% ============================================================

%% Setup
% Clear previous PCA variables and specific SDF data
clear pca_* nonviol_sdf

%% ------------------------------------------------------------
% Loop through each neuron (using parfor if available)
% ------------------------------------------------------------
for neuron_i = 1:size(spike_log,1)

    % Display progress in console
    fprintf('Neuron %i of %i \n', neuron_i, size(spike_log,1));

    % Load spike data and event table for this neuron
    sdf_in = load(fullfile(dirs.root, 'data', 'spike', ...
        [spike_log.session{neuron_i} '_' spike_log.unitDSP{neuron_i} '.mat']));
    event_table_in = load(fullfile(dirs.mat_data, 'mat', ...
        [spike_log.session{neuron_i} '.mat']), 'event_table');

    % ------------------------------------------------------------
    % Extract nonviolation SDFs (only rewarded trials)
    % ------------------------------------------------------------
    nonviol_mask = strcmp(event_table_in.event_table.cond_label, 'nonviol') & ...
                   ~isnan(event_table_in.event_table.rewardOnset_ms) &...
                   ismember(event_table_in.event_table.cond_value, [1,3,5,7]);
    
    viol_mask = strcmp(event_table_in.event_table.cond_label, 'viol') &...
                   ismember(event_table_in.event_table.cond_value, [15 16]);

    nonviol_sdf = sdf_in.sdf.sequenceOnset(nonviol_mask, :);
    viol_sdf = sdf_in.sdf.sequenceOnset(viol_mask, :);

    all_sdf = [nonviol_sdf; viol_sdf];

    % ------------------------------------------------------------
    % Baseline normalization (–200 ms to 0 ms relative window)
    % ------------------------------------------------------------
    baseline_window = 800:1000; % Adjust if sampling window differs
    baseline_fr_mean = nanmean(nanmean(all_sdf(:, baseline_window)));
    baseline_fr_std  = nanstd(nanmean(all_sdf(:, baseline_window)));

    % ------------------------------------------------------------
    % Compute smoothed & normalized SDF (mean over nonviolent trials)
    % ------------------------------------------------------------
    pca_sdf_out_nonviol(neuron_i,:) = smooth( ...
        (nanmean(nonviol_sdf) - baseline_fr_mean) ./ baseline_fr_std, 100);
    
    pca_sdf_out_viol(neuron_i,:) = smooth( ...
        (nanmean(viol_sdf) - baseline_fr_mean) ./ baseline_fr_std, 100);
    
end


%%
% Define time window for analysis (-200 ms to 3000 ms)
timewin = [-563:1:1126] + 1126 ;
timewin_idx = find(ismember(ops.timewin, timewin));  % Get the index of the time window

frontal_neuron_idx(129) = []

signal_in = {};
signal_in = {pca_sdf_out_nonviol(frontal_neuron_idx, timewin_idx), 
             pca_sdf_out_viol(frontal_neuron_idx, timewin_idx)};

[pc_out, pc_shuf_out] = get_xcond_pca(signal_in);

figuren;
plot3(pc_out{1}(1,:), pc_out{1}(2,:), pc_out{1}(3,:))
plot3(pc_out{2}(1,:), pc_out{2}(2,:), pc_out{2}(3,:))

scatter3(pc_out{1}(1,563), pc_out{1}(2,563), pc_out{1}(3,563), 'filled')
scatter3(pc_out{2}(1,563), pc_out{2}(2,563), pc_out{2}(3,563), 'filled')


figuren;
nsubplot(1,2,1,1)
plot(timewin - 1126,nanmean(pca_sdf_out_nonviol(frontal_neuron_idx, timewin_idx)))
plot(timewin - 1126,nanmean(pca_sdf_out_viol(frontal_neuron_idx, timewin_idx)))

nsubplot(1,2,1,2)
plot(timewin - 1126,nanmean(pca_sdf_out_nonviol(auditory_neuron_idx, timewin_idx)))
plot(timewin - 1126,nanmean(pca_sdf_out_viol(auditory_neuron_idx, timewin_idx)))
legend


test = pca_sdf_out_nonviol(frontal_neuron_idx, timewin_idx);

[r, c] = find(test == max(test(:) ))


