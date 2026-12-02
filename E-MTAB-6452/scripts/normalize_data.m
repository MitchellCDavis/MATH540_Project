%% normalize data

%load all_counts.txt.gz

%data = gunzip('C:\Users\lukeh\OneDrive\UM\SCHOOL\Math 540\proj\MATH540_Project\processed_data\all_counts.txt.gz'); %edit path for your own sake
countsDat = readtable('C:\Users\lukeh\OneDrive\UM\SCHOOL\Math 540\proj\MATH540_Project\processed_data\all_counts.txt');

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

%pull out seperate tables for info, samples, and controls. order them based
%on time

infoTable = countsDat(:, 1:6);
sampleTable = countsDat(:, [10 8 9 11 7 ]);
sampleTable.Properties.VariableNames = countsDat.Properties.VariableNames([10 8 9 11 7]);

controlTable = countsDat(:, [14 13 12]);
controlTable.Properties.VariableNames = countsDat.Properties.VariableNames([14 13 12]);

%% do deseq2 normalization to get coeffs and stuff

addpath('C:\Users\lukeh\OneDrive\UM\SCHOOL\Math 540\proj\MATH540_Project\DESeq2-matlab-master')


% Time-sorted starvation and control samples
allCounts = [infoTable(:,1), sampleTable, controlTable];


%% DESeq-style normalization using all samples together --> https://github.com/jbmorlot/DESeq2-matlab

% Extract raw counts
% Rows = genes, columns = samples
K = double(allCounts{:, 2:end});

% Geometric mean for each gene across all 8 samples
geoMeans = geomean(K, 2);

% Exclude genes with zero geometric mean
validGenes = geoMeans > 0;

% Calculate count/geometric-mean ratios
ratios = K(validGenes,:) ./ geoMeans(validGenes);

% Estimate one size factor per sample
sizeFactors = median(ratios, 1);

% Center size factors around geometric mean of 1
sizeFactors = sizeFactors / geomean(sizeFactors);

% Normalize counts
normalizedCounts = K ./ sizeFactors;

% Store sample names and size factors
sampleNames = allCounts.Properties.VariableNames(2:end);

sizeFactorTable = table( ...
    string(sampleNames)', sizeFactors', ...
    'VariableNames', {'Sample','SizeFactor'});

disp(sizeFactorTable);

% Columns 1-5: starvation (6, 15, 30, 72, 120 h)
starvationNorm = normalizedCounts(:, 1:5);

% Columns 6-8: controls (6, 30, 120 h)
controlNorm = normalizedCounts(:, 6:8);

starvationTimes = [6 15 30 72 120];
controlTimes = [6 30 120];

geneIDs = string(allCounts{:,1});

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(fileparts(scriptDir));
saveFile = fullfile(projectDir, 'processed_data', 'normalizedExpression.mat');

save(saveFile, ...
    'normalizedCounts', 'starvationNorm', 'controlNorm', ...
    'starvationTimes', 'controlTimes', 'geneIDs', ...
    'sizeFactors', 'sizeFactorTable');

%% check that worked

disp(size(normalizedCounts))

