% Script to perform data dimensionality reduction on the low-level auditory
% features of stimuli and correlated those scores with the brain spaces of
% experiment OA (after hyperalignment)

% Caterina Pedersini - August 2025
% cpedersini86@gmail.com

clearvars; close all;

baseDir = uigetdir(pwd, 'Select the base directory');
addpath(genpath(fullfile(baseDir, 'scripts/toolbox')));
addpath(genpath(getenv('FREESURFER_HOME'))); % Ensure FREESURFER_HOME is set
setenv('SUBJECTS_DIR', fullfile(baseDir, 'scripts'));

githubDir = uigetdir(pwd, 'Select the GitHub directory');
addpath(genpath(fullfile(githubDir, 'cvncode'))); % https://github.com/cvnlab/cvncode
addpath(genpath(fullfile(githubDir, 'knkutils'))); % https://github.com/cvnlab/knkutils
addpath(genpath(fullfile(githubDir, 'gifti'))); % https://github.com/gllmflndn/gifti

hemi = {'lh' 'rh'};

% Define the ROIs 
ROIsFolder = fullfile(baseDir, 'scripts/fsaverage/atlasmgz/');
roiLabel = readtable(fullfile(ROIsFolder, 'Glasser2016_ColorLUT.txt'));
roiIdx = get_roi('fsaverage', ROIsFolder); % two columnn vector, one for left hemi and one for right hemi
list = roiLabel.LabelName_(2:end);

subjects = {'sc001' 'sc002' 'sc003' 'sc004' 'sc005' 'sc006' 'sc007' 'sc008' 'sc009' 'sc010' ...
    'sc011' 'sc012' 'sc013' 'sc014' 'sc015' 'sc016' 'sc017' 'sc018' 'sc019' 'sc020'};

iROI = [124 125 107 129 24 174 173 175 128 123 178 103 104 130 131 176 132 177 133 134 172 135 136 18 139 140 150 151 28 25 105 74 75 76];

ROI_selected = []; % A4 and STSda



%% Acoustic data: load low-level features data

data = readtable(fullfile(baseDir, 'low_level_features.csv'));
data(:,2:4)= [];
data(:,(9:10)) = [];
X = table2array(data(:,2:end));

% Data dimensionality reduction (acoustic data)
Xz = zscore(X);   % rows = sounds, columns = features
[coeff, scores_sound, ~,~, explained] = pca(Xz);


figure;

% Define a 2x2 tiled layout
t = tiledlayout(1,2, 'TileSpacing','compact','Padding','compact');

% Top-left: correlation matrix
nexttile(1);
R = corr(X);       % correlation matrix (9x9)
imagesc(R); colorbar; clim([-1 1]);
title('Acoustic Features Correlation Matrix');
xticks(1:(width(data)-1));
xticklabels(data.Properties.VariableNames(2:end));
yticks(1:(width(data)-1));
yticklabels(data.Properties.VariableNames(2:end));
set(gca, 'FontSize', 14);

% Top-right: PCA variance explained
nexttile(2);
yyaxis left
bar(explained);
ylabel('Variance Explained (%)');
yyaxis right
plot(cumsum(explained), 'o-', 'LineWidth', 1.5);
ylabel('Cumulative Variance Explained (%)');
xlabel('Principal Component');
title('PCA Variance Explained');
set(gca, 'FontSize', 14);
grid on;

% Bottom: scatter plot spanning both columns
nexttile(3);
figure
hold on;
labels = {'Humans','Instruments','Animals'};
cmap = lines(numel(labels));

for g = 1:numel(labels)
    idx = ((g-1)*48 + 1):(g*48);
    scatter3(scores_sound(idx,1), scores_sound(idx,2), scores_sound(idx,3), ...
             50, cmap(g,:), 'filled', 'DisplayName', labels{g});
end

xlabel('PC1');
ylabel('PC2');
zlabel('PC3');
title('Acoustic Features in PCA space');
legend('Location','best');
set(gca, 'FontSize', 14);
grid on;
hold off;
view(3);



%% Load the scores aligned across subjects, for experiment object-alone (3)

path_results = fullfile(baseDir, 'results_balanced');

% there is NO difference between loading shift or NOshift data, as we are only taking the experiment 3 as neural data
label_exp = 'aligned_NoScaling_EDObjects_Shift';

StatDir = fullfile(path_results, 'figures/examplers/copes/mean/Hyperalignment_scores_3PCs', label_exp);

% load any matrix of aligned scores, of any region, to extract the order of
% rows, to match the exemplars
load(fullfile(StatDir,  'MBelt/scores_aligned_lh.mat'));
scores_exp3 = scores_aligned(3,:);

% Match the examplers for experiment 3 and the acoustic features
acousticLabelsClean = cellfun(@(x) erase(x,'.wav'), table2array(data(:,1)), 'UniformOutput', false);
acousticLabelsClean = lower(acousticLabelsClean);
neuralLabelsClean = lower(scores_exp3{1,1}(:,1));  % adjust as needed

idxA = [];
idxB = [];
split_label = @(s) regexp(s, '(.*?)(\d+)$', 'tokens', 'once');

for i = 1:length(neuralLabelsClean)
    tokenA = split_label(neuralLabelsClean{i});  % your custom function
    prefixA = tokenA{1};
    numA = str2double(tokenA{2});

    for j = 1:length(acousticLabelsClean)
        tokenB = split_label(acousticLabelsClean{j});
        prefixB = tokenB{1};
        numB = str2double(tokenB{2});

        if j <= 96
            if ismember(prefixB(end), 'p')
                prefixC = ['hum_' prefixB(1:end-1)];
            elseif ismember(prefixB(end), 'i')
                prefixC = ['ins_' prefixB(1:end-1)];
            end
        else
            prefixC = ['ani_' prefixB];
        end

        % Match if prefixes are equal (or one contains the other) and number is the same
        if contains(prefixC, prefixA(10:end)) && numA == numB
            idxA(end+1) = i;
            idxB(end+1) = j;
            break;  % move to next i
        end
    end
end

% Reorder acoustic data to match neural order
acousticLabelsClean_ordered = acousticLabelsClean(idxB, :);

% reorder the scores derived from the low-level acoustic features
scores_sound_order = scores_sound(idxB, :);





%% Pure overal correlation and Procrustes Distance

for hemi_i = 1:length(hemi)

    for ROI_i = 1:length(iROI)
        
        % load the aligned scores (aligned across subjects)
        load(fullfile(StatDir,  strtrim(list{iROI(ROI_i)}), ['scores_aligned_' hemi{hemi_i} '.mat']));
        
        % select experiment 3
        scores_exp3 = scores_aligned(3,:);


        %% Procustes of the acoustic scores to the neural data
        
        for sub_i = 1:length(subjects)
        
            Y{ROI_i,sub_i} = cell2mat(scores_exp3{1,sub_i}(:,2:4));
            %Y{ROI_i,sub_i} = (scores_exp3{sub_i,1}(:,2:4));
            S = (scores_sound_order(:,1:3));
            
            % procrustes distance between matrices (reference = first input)
            [d, Z, transform] = procrustes(Y{ROI_i,sub_i}, S, 'Scaling', true);
            
            distance{hemi_i}(sub_i,ROI_i) = d;            % Procrustes distance
            aligned_scores_sound{ROI_i,sub_i} = Z;        % aligned acoustic manifold
            scaling_factor(sub_i, ROI_i) = transform.b;   % scaling applied
       
            % overall correlation between matrices
            % r_overall{hemi_i}(sub_i,ROI_i) = corr(aligned_scores_sound{ROI_i,sub_i}(:), Yz{ROI_i,sub_i}(:));

            nPerm = 10000; % number of shuffles
            perm_dist = nan(nPerm,1);

            for p = 1:nPerm
                perm_idx = randperm(size(S,1)); % shuffle stimulus rows
                S_perm = S(perm_idx,:);
                perm_dist(p) = procrustes(Y{ROI_i,sub_i}, S_perm, 'Scaling', true);
            end

            % p-value: proportion of random fits better than observed
            p_val{hemi_i}(sub_i,ROI_i) = mean(perm_dist <= distance{hemi_i}(sub_i,ROI_i));

        end

        if ismember(iROI(ROI_i), ROI_selected)
            labels = {'Animals', 'Humans','Instruments'};
            % animals -> blue
            % humans -> red
            % instruments => yellow
            cmap = lines(numel(labels));

            % mean across subjects
            tmp = cat(3, Y{ROI_i, :});            
            Y_scores = median(tmp, 3);
            tmp_acoustic = cat(3, aligned_scores_sound{ROI_i, :}); 
            Z = median(tmp_acoustic, 3);  % aligned acoustic
            
            % Rescale acoustic for plotting
            scale_factor_plot = std(Y_scores(:)) / std(Z(:));
            Z_plot = Z; % * scale_factor_plot; % DON"T use it as I'm scaling already the distance
            
            figure; hold on;
            subplot(1,2,1); hold on;
            for g = 1:numel(labels)
                idx = ((g-1)*48 + 1):(g*48);   % adjust nStimuli per category
                scatter3(Y_scores(idx,1), Y_scores(idx,2), Y_scores(idx,3), ...
                         50, cmap(g,:), 'filled', 'DisplayName',[labels{g} ' (Neural)']);
            end
            xlabel('PC1', 'FontSize', 18); ylabel('PC2', 'FontSize', 18); zlabel('PC3', 'FontSize', 18);
            title(strtrim(list{iROI(ROI_i)}));
            grid on; view(3);
            set(gca, 'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', [])
            hold off;

            subplot(1,2,2); hold on;           
            for g = 1:numel(labels)    
                idx = ((g-1)*48 + 1):(g*48);   % adjust nStimuli per category            
                % Plot acoustic points
                scatter3(Z_plot(idx,1), Z_plot(idx,2), Z_plot(idx,3), ...
                         50, cmap(g,:), 'o', 'LineWidth', 1.2, ...
                         'DisplayName',[labels{g} ' (Acoustic)']);
            
            end
            xlabel('PC1', 'FontSize', 18); ylabel('PC2', 'FontSize', 18); zlabel('PC3', 'FontSize', 18);
            title(strtrim(list{iROI(ROI_i)}));
            grid on; view(3);
            set(gca, 'XTickLabel', [], 'YTickLabel', [], 'ZTickLabel', [])
            hold off;

            % % Draw vectors from acoustic to neural points
            % for i = 1:length(idx)
            %     quiver3( ...
            %         Z_plot(idx(i),1), Z_plot(idx(i),2), Z_plot(idx(i),3), ... % start point
            %         Y_scores(idx(i),1)-Z_plot(idx(i),1), ...
            %         Y_scores(idx(i),2)-Z_plot(idx(i),2), ...
            %         Y_scores(idx(i),3)-Z_plot(idx(i),3), ...
            %         0, 'LineWidth', 0.8, 'Color', cmap(g,:)); % set color here
            % end      
            
            %legend('show','Location','bestoutside');

        end

    end

   
end

% % mean across subjects
% r_overall_mean(:,1) = mean(r_overall{1},1);
% r_overall_mean(:,2) = mean(r_overall{2},1);
distance_mean(:,1) = median(distance{1},1);
distance_mean(:,2) = median(distance{2},1);
p_mean(:,1) = mean(p_val{1},1);
p_mean(:,2) = mean(p_val{2},1);

sem_distance(:,1)  = std(distance{1},0,1) ./ sqrt(20);
sem_distance(:,2)  = std(distance{2},0,1) ./ sqrt(20);



%% Plot the mean procrustes distances + SEM (BarPlot)

% Your 35 ROI names (from iROI)
selected_ROIs = list(iROI);  

% Define groups (only ROIs in your list)
primary_auditory = {'A1'};
secondary_auditory = {'A4','A5','PBelt','LBelt','MBelt','TA2'};
temporal = {'STSdp','STSda','STGa','STSvp','STSva','TE1a','TE1m','TE1p','TE2a','TE2p','TF','TGd','TGv','FFC'};
parietal = {'TPOJ1','TPOJ2','PGi','PGs','STV','PSL','PFcm','PI','52','RI'};
frontal = {'44','45','47l'};


% Make sure all groups are row cell arrays
primary_auditory   = primary_auditory(:)';
secondary_auditory = secondary_auditory(:)';
temporal           = temporal(:)';
parietal           = parietal(:)';
frontal            = frontal(:)';

% Concatenate
ordered_ROIs = [primary_auditory, secondary_auditory, temporal, parietal, frontal];


% Find indices in your iROI list
[~, new_order] = ismember(ordered_ROIs, selected_ROIs);  

% Reorder data
distance_mean_ordered = distance_mean(new_order, :);
sem_distance_ordered  = sem_distance(new_order, :);

% Define colors for each functional group
group_colors = [...
    0.9 0.9 0.9;  % primary auditory - light gray
    0.8 0.9 1;    % secondary auditory - light blue
    1 0.9 0.8;    % temporal - light orange
    0.9 1 0.9;    % parietal - light green
    1 0.8 0.9     % frontal - light pink
];

% Number of ROIs in each group
group_sizes = [length(primary_auditory), length(secondary_auditory), length(temporal), length(parietal), length(frontal)];

% Compute start and end positions for each group
group_start = cumsum([1, group_sizes(1:end-1)]);
group_end   = cumsum(group_sizes);

figure;

% LEFT HEMISPHERE
%subplot(1,2,1)
hold on

% Draw colored backgrounds
for g = 1:length(group_sizes)
    rectangle('Position',[group_start(g)-0.5, 0.8, group_end(g)-group_start(g)+1, 0.2],...
              'FaceColor',group_colors(g,:), 'EdgeColor','none');
end

% Plot bars on top
errorbar(1:length(new_order), distance_mean_ordered(:,1), sem_distance_ordered(:,1), 'k','LineStyle','none','LineWidth',1.5);
xlabel('ROI - LH'); ylabel('Procrustes distance'); ylim([0.8 1]); xlim([0 length(new_order)+1]);
grid on;
xticks(1:length(new_order));
xticklabels(ordered_ROIs);
xtickangle(45);
ax = gca;
ax.XAxis.FontSize = 10;
set(gca, 'TickLength', [0.02 0.02]);


%subplot(1,2,2)
figure
hold on
% Draw colored backgrounds
for g = 1:length(group_sizes)
    rectangle('Position',[group_start(g)-0.5, 0.8, group_end(g)-group_start(g)+1, 0.2],...
              'FaceColor',group_colors(g,:), 'EdgeColor','none');
end

% Plot bars
errorbar(1:length(new_order), distance_mean_ordered(:,2), sem_distance_ordered(:,2), 'k','LineStyle','none','LineWidth',1.5);
xlabel('ROI - RH'); ylabel('Procrustes distance'); ylim([0.8 1]); xlim([0 length(new_order)+1]);
grid on;
xticks(1:length(new_order));
xticklabels(ordered_ROIs);
xtickangle(45);
ax = gca;
ax.XAxis.FontSize = 10;
set(gca, 'TickLength', [0.02 0.02]);

sgtitle('Neural-acoustic manifold similarity across ROIs (lower = more similar)');





%% Plot the results on the brain surface

hSize = get_surfsize('fsaverage'); 
hSizeIdx = [1, hSize(1); hSize(1)+1, sum(hSize)]; % Hemisphere indexing

% % Initialize p-value maps with NaN (or zeros) to store values for all ROIs
% R_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
% R_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere
DIST_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
DIST_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere
P_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
P_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere

for ROI_i = 1:length(iROI)
    % Get the indices of vertices belonging to each ROI in the Glasser Atlas
    indx_lh = (roiIdx(:,1) == iROI(ROI_i));
    indx_rh = (roiIdx(:,2) == iROI(ROI_i));

    % % Assign the p-value to all vertices in the ROI (keeping previous values)
    % R_map_lh(indx_lh) = r_overall_mean(ROI_i,1);
    % R_map_rh(indx_rh) = r_overall_mean(ROI_i,2);
    DIST_map_lh(indx_lh) = distance_mean(ROI_i,1);
    DIST_map_rh(indx_rh) = distance_mean(ROI_i,2);
    P_map_lh(indx_lh) = p_mean(ROI_i,1);
    P_map_rh(indx_rh) = p_mean(ROI_i,2);

end

% Plot the results on the lateral surface of the brain
vals = [DIST_map_lh; DIST_map_rh]; 
min_vals = min(vals);
max_vals = max(vals);
vals_p = [P_map_lh; P_map_rh]; 
vals(vals_p>0.05) = NaN; % Plot only significant results after the permutations

% Generate RGB image from cvnlookup
[~,~, rgbimg] = cvnlookup('fsaverage', 6, vals, [min_vals max_vals], jet, [], [], [], ...
                          {'rgbnan',1,'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames',0});

imshow(rgbimg);
axis image off;
axis off;

% Add colorbar below the tile
colormap(jet)
cb = colorbar('SouthOutside');
ylabel(cb,'Procrustes Distance','Rotation',360);
clim([min_vals max_vals])
title('Alignment manifolds')
set(gca, 'FontSize', 14);



%% Stimulus-wise correlation for each PC weighted by the variance explained by each PC
% 
% for hemi_i = 1:length(hemi)
%     for ROI_i = 1:length(iROI)
% 
%         % Load the aligned scores (aligned across subjects)
%         load(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['scores_aligned_' hemi{hemi_i} '.mat']));
%         load(fullfile(StatDir, strtrim(list{iROI(ROI_i)}), ['VarianceExplained_' hemi{hemi_i} '.mat']));
% 
%         % Select experiment 3
%         scores_exp3 = scores_aligned(3,:);
% 
%         for sub_i = 1:length(subjects)
% 
%             % Neural scores for this subject (stimuli x PCs)
%             X = cell2mat(scores_exp3{1, sub_i}(:, 2:8));
% 
%             % Acoustic scores (already reordered to match stimuli)
%             Y = scores_sound_order;  % stimuli x PCs (144 x 7)
% 
%             % Procrustes alignment (optional, for geometric distance)
%             [distance{hemi_i}(sub_i, ROI_i), aligned_Y, ~] = procrustes(X, Y, 'Scaling', false);
% 
%             % Stimulus-wise correlation for each PC
%             nPC = size(X,2);
%             stimCor = zeros(1, nPC);
%             for pc = 1:nPC
%                 stimCor(pc) = corr(X(:, pc), aligned_Y(:, pc));
%             end
% 
%             % Load neural explained variance for weighting (from PCA)
%             explained_neural = explained{sub_i, 3}(1:7,1)';  % 1 x nPC
% 
%             % Weighted mean correlation across PCs for this subject and
%             % ROI, weight by the variance explain by that PC
%             ROI_similarity{hemi_i}(sub_i, ROI_i) = sum(stimCor .* explained_neural) / sum(explained_neural);
% 
%         end
%     end
% end
% 
% r_overall_mean(:,1) = mean(ROI_similarity{1},1);
% r_overall_mean(:,2) = mean(ROI_similarity{2},1);
% 
% hSize = get_surfsize('fsaverage'); 
% hSizeIdx = [1, hSize(1); hSize(1)+1, sum(hSize)]; % Hemisphere indexing
% 
% % Initialize p-value maps with NaN (or zeros) to store values for all ROIs
% R_map_lh = NaN(size(roiIdx, 1), 1);  % Left hemisphere
% R_map_rh = NaN(size(roiIdx, 1), 1);  % Right hemisphere
% 
% for ROI_i = 1:length(iROI)
%     % Get the indices of vertices belonging to each ROI in the Glasser Atlas
%     indx_lh = (roiIdx(:,1) == iROI(ROI_i));
%     indx_rh = (roiIdx(:,2) == iROI(ROI_i));
% 
%     % Assign the p-value to all vertices in the ROI (keeping previous values)
%     R_map_lh(indx_lh) = r_overall_mean(ROI_i,1);
%     R_map_rh(indx_rh) = r_overall_mean(ROI_i,2);
% end
% 
% % Plot the results on the lateral surface of the brain
% vals = [R_map_lh; R_map_rh]; 
% %vals(vals_p>0.05) = nan;
% 
% [~,~, rgbimg] = cvnlookup('fsaverage',6,vals,[min(vals) max(vals)],(jet),[],[],[],{'rgbnan',1, 'roiname',{'Glasser2016'},'roicolor',{'k'},'drawroinames', 0});
% 
% % Plot and save the image
% imshow(rgbimg);
% axis image off;
% axis off;
% 
% % Setup color bar
% colormap((jet))
% cb = colorbar('SouthOutside');
% set(gca,'FontSize',20)
% ylabel(cb,'Overall Correlation','Rotation',360);
% clim([min(vals) max(vals)]) % range of the colorbar    
% 
