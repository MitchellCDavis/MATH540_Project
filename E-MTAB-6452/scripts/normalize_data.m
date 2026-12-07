%% normalize data

%load all_counts.txt.gz

%data = gunzip('C:\Users\lukeh\OneDrive\UM\SCHOOL\Math 540\proj\MATH540_Project\processed_data\all_counts.txt.gz'); %edit path for your own sake
%countsDat = readtable('C:\Users\lukeh\OneDrive\UM\SCHOOL\Math 540\proj\MATH540_Project\processed_data\all_counts.txt');
countsDat = readtable('Users/davissineath/Research/class/MATH540_Project/processed_data/all_counts.txt');

%% rename the headers to something a little more interpretable than the ERR...

countsDat.Properties.VariableNames(7:14) = { ...
    'm120_starvation_120h_reads', ...
    'm15_starvation_15h_reads', ...
    'm30_starvation_30h_reads', ...
    'm6_starvation_6h_reads', ...
    'm72_starvation_72h_reads', ...
    'p120_control_120h_reads', ...
    'p30_control_30h_reads', ...
    'p6_control_6h_reads'};


%filter to the protein_coding_gene_ids.txxt

proteinRows = readtable('Users/davissineath/Research/class/MATH540_Project/processed_data/protein_coding_gene_ids.txt');
ids = proteinRows{:,1};
idx = ismember(countsDat.Geneid, ids);
countsDat = countsDat(idx,:);


%pull out seperate tables for info, samples, and controls. order them based
%on time

infoTable = countsDat(:, 1:6);
sampleTable = countsDat(:, [10 8 9 11 7 ]);
sampleTable.Properties.VariableNames = countsDat.Properties.VariableNames([10 8 9 11 7]);

controlTable = countsDat(:, [14 13 12]);
controlTable.Properties.VariableNames = countsDat.Properties.VariableNames([14 13 12]);

%% do deseq2 normalization to get coeffs and stuff

%addpath('C:\Users\lukeh\OneDrive\UM\SCHOOL\Math 540\proj\MATH540_Project\DESeq2-matlab-master')


% Time-sorted starvation and control samples
allCounts = [infoTable(:,1), sampleTable, controlTable];


%% DESeq-style normalization. median of ratios. NOT doing the full pipeline, because it splits into two matrices and then we can't do apples to apples of starve and control --> https://github.com/jbmorlot/DESeq2-matlab

% Normalize all 8 samples together so they share a common scale. Sample
% order is m6, m15, m30, m72, m120, p6, p30, p120 (see the variable
% infoTable)

% Extract raw counts
K = double(allCounts{:, 2:end});

% Calculate geometric mean for each gene across all samples
geoMeans = geomean(K, 2);

% Exclude genes with a geometric mean of zero (there's just no count)
validGenes = geoMeans > 0;

% Calculate ratios of counts to geometric means
ratios = K(validGenes,:) ./ geoMeans(validGenes);

% Calculate one size factor for each sample
sizeFactors = median(ratios, 1);

% Center size factors so their geometric mean is 1
sizeFactors = sizeFactors ./ geomean(sizeFactors);

% Normalize all counts using the shared size factors
normalizedCounts = K ./ sizeFactors;

%% Log-transform normalized counts

logCounts = log2(normalizedCounts + 1);

%% Gene-wise standardization (optional)

geneMean = mean(logCounts, 2);
geneStd = std(logCounts, 0, 2);

% Prevent division by zero
geneStd(geneStd == 0) = 1;

zscoreCounts = (logCounts - geneMean) ./ geneStd;

%% Organize normalized expression by condition

% DESeq-normalized counts
starvationNorm = normalizedCounts(:, 1:5);
controlNorm = normalizedCounts(:, 6:8);

% Log-normalized counts
starvationLog = logCounts(:, 1:5);
controlLog = logCounts(:, 6:8);

% Standardized log-normalized counts
starvationZscore = zscoreCounts(:, 1:5);
controlZscore = zscoreCounts(:, 6:8);

% Time vectors
starvationTimes = [6 15 30 72 120];
controlTimes = [6 30 120];

%% Save normalized data

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(fileparts(scriptDir));

saveFile = fullfile(projectDir, 'processed_data', ...
    'normalizedExpression.mat');

save(saveFile, ...
    'normalizedCounts', 'starvationNorm', 'controlNorm', ...
    'logCounts', 'starvationLog', 'controlLog', ...
    'zscoreCounts', 'starvationZscore', 'controlZscore', ...
    'starvationTimes', 'controlTimes', 'geneIDs', ...
    'sizeFactors', 'sizeFactorTable');

%% Check output
disp('Normalized expression matrix dimensions:')
disp(size(normalizedCounts))
