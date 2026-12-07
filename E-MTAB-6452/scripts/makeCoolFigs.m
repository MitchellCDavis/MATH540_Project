%% load data

% dataSample = normalizedCounts(:, 1:5);
% dataControl = normalizedCounts(:, 6:end);

sampleColHours = [6, 15, 30, 72, 120];
controlColHours = [6, 30, 120];

sampleResuts = geneDMD(starvationLog, sampleColHours, 7);
controlResults = geneDMD(controlLog, controlColHours, 7);



%% DMD VISUALIZATION
% Compare starvation and control DMD results

% Number of top genes to include per mode in correlation matrix
topN = 50;

geneNames = string(infoTable{:, 1});

visualizeDMD(sampleResuts, geneNames, 'Starvation', topN);
visualizeDMD(controlResults, geneNames, 'Control', topN);



function visualizeDMD(results, geneNames, condition, topN)

    Phi = results.modes;
    lambda = results.dmdEigs;
    omega = results.dmdContiniousEigs;
    r = results.rank;

    geneNames = string(geneNames);

    % 1. EIGENVALUES

    figure('Name',[condition ' Eigenvalues']);

    theta = linspace(0,2*pi,300);

    plot(cos(theta),sin(theta),'k--','LineWidth',1.2);
    hold on;

    scatter(real(lambda),imag(lambda),100,'filled');

    for k = 1:r
        text(real(lambda(k)),imag(lambda(k)), ...
            sprintf('  Mode %d',k));
    end

    xline(0,'k:');
    yline(0,'k:');

    axis equal;
    grid on;

    xlabel('Real');
    ylabel('Imaginary');
    title([condition ': DMD Eigenvalues']);


    % 2. GROWTH / DECAY RATES

    figure('Name',[condition ' Growth Rates']);

    bar(results.growthRate);

    yline(0,'k--');

    xticks(1:r);
    xlabel('Mode');
    ylabel('Growth rate (hour^{-1})');

    title([condition ': Mode Growth Rates']);
    grid on;


    % 3. TEMPORAL MODE CONTRIBUTIONS

    figure('Name',[condition ' Mode Dynamics']);

    % Account for the spatial magnitude of each mode
    modeNorms = vecnorm(Phi,2,1);

    modeContributions = abs(results.dataDynamics) .* ...
        modeNorms(:);

    plot(results.timeVec(1:end-1), ...
        modeContributions','LineWidth',1.8);

    xlabel('Time (hours)');
    ylabel('Mode contribution magnitude');

    title([condition ': Temporal Mode Contributions']);

    legend(compose('Mode %d',1:r), ...
        'Location','best');

    grid on;


    % 4. SELECT GENES BASED ON DOMINANT MODE

    % Assign each gene to the mode with its largest absolute loading
    [~,dominantMode] = max(abs(Phi),[],2);

    selectedGenes = [];
    groupCenters = [];
    groupEnds = [];

    for k = 1:r

        % Genes assigned to this mode
        idx = find(dominantMode == k);

        % Rank by absolute loading in this mode
        [~,order] = sort(abs(Phi(idx,k)),'descend');

        % Keep strongest genes
        n = min(topN,length(order));

        idx = idx(order(1:n));

        selectedGenes = [selectedGenes; idx];

        groupCenters(k) = length(selectedGenes) - n/2;
        groupEnds(k) = length(selectedGenes);

    end


    % 5. CORRELATION MATRIX

    % Selected genes x time points
    selectedData = results.dataInterp(selectedGenes,:);

    % Calculate gene-gene Pearson correlations
    C = corr(selectedData','Rows','pairwise');

    figure('Name',[condition ' Gene Correlation']);

    imagesc(C,[-1 1]);

    axis image;
    colorbar;

    colormap(gca,jet);

    xlabel('Genes grouped by dominant DMD mode');
    ylabel('Genes grouped by dominant DMD mode');

    title([condition ': Gene Correlation by DMD Mode']);

    % Mark mode boundaries
    hold on;

    for k = 1:r-1
        xline(groupEnds(k)+0.5,'w--','LineWidth',1.5);
        yline(groupEnds(k)+0.5,'w--','LineWidth',1.5);
    end

    xticks(groupCenters);
    yticks(groupCenters);

    xticklabels(compose('Mode %d',1:r));
    yticklabels(compose('Mode %d',1:r));

    set(gca,'TickLength',[0 0]);


    % 6. TOP GENES PER MODE

    % for k = 1:r
    % 
    %     idx = find(dominantMode == k);
    % 
    %     [~,order] = sort(abs(Phi(idx,k)),'descend');
    % 
    %     n = min(15,length(order));
    % 
    %     idx = idx(order(1:n));
    % 
    %     geneTable = table( ...
    %         geneNames(idx), ...
    %         abs(Phi(idx,k)), ...
    %         'VariableNames',{'Gene','Loading'});
    % 
    %     fprintf('\n%s - MODE %d\n',condition,k);
    %     fprintf('Growth rate: %.5f / hour\n', ...
    %         results.growthRate(k));
    % 
    %     disp(geneTable);
    % 
    % end
    % 6. TOP 20 GENES PER MODE

    for k = 1:r

        % Rank all genes by absolute loading in this mode
        [loadings, idx] = sort(abs(Phi(:,k)), 'descend');

        % Select top 20 genes
        n = min(20, length(idx));
        idx = idx(1:n);

        % Create table
        geneTable = table( ...
            geneNames(idx), ...
            loadings(1:n), ...
            'VariableNames', {'Gene', 'Loading'});

        fprintf('\n%s - MODE %d\n', condition, k);
        fprintf('Growth rate: %.5f / hour\n', ...
            results.growthRate(k));

        disp(geneTable);

    end

end

%% R2 thing 

% DMD R-SQUARED VS NUMBER OF MODES
% Starvation data

% sampleData = normalizedCounts(:,1:5);
sampleData = starvationLog;
sampleHours = [6 15 30 72 120];

maxModes = 8;

R2_global = zeros(maxModes,1);
R2_withinGene = zeros(maxModes,1);
R2_medianGene = zeros(maxModes,1);

actualRanks = zeros(maxModes,1);

% Time relative to first measurement
t = sampleHours - sampleHours(1);

% Remove genes with essentially no temporal variation
geneMean = mean(sampleData,2);
geneSST = sum((sampleData-geneMean).^2,2);

validGenes = geneSST > 1e-12;

for N = 1:maxModes

    fprintf('Running DMD with %d modes...\n',N);

    results = geneDMD(sampleData,sampleHours,N);

    actualRanks(N) = results.rank;

    % Extract DMD results
    Phi = results.modes;
    b = results.dataAmps(:);
    omega = results.dmdContiniousEigs(:);

    % Reconstruct original measurement times
    timeDynamics = exp(omega*t);

    modalDynamics = bsxfun(@times,b,timeDynamics);

    reconstructedData = real(Phi*modalDynamics);

    %A. GLOBAL R-SQUARED

    actual = sampleData(:);
    predicted = reconstructedData(:);

    SSE = sum((actual-predicted).^2);
    SST = sum((actual-mean(actual)).^2);

    R2_global(N) = 1-SSE/SST;


    % B. WITHIN-GENE R-SQUARED

    % Center each gene around its own temporal mean
    actualCentered = sampleData(validGenes,:) - ...
        geneMean(validGenes);

    predictedCentered = reconstructedData(validGenes,:) - ...
        mean(reconstructedData(validGenes,:),2);

    SSE = sum((actualCentered(:)-predictedCentered(:)).^2);

    SST = sum(actualCentered(:).^2);

    R2_withinGene(N) = 1-SSE/SST;


    % C. MEDIAN GENE-WISE R-SQUARED

    actualValid = sampleData(validGenes,:);
    predictedValid = reconstructedData(validGenes,:);

    geneSSE = sum((actualValid-predictedValid).^2,2);

    geneR2 = 1-geneSSE./geneSST(validGenes);

    R2_medianGene(N) = median(geneR2);

end


% PLOT RESULTS

figure;

bar(1:maxModes,[R2_global R2_withinGene R2_medianGene]);

xlabel('Number of DMD modes');
ylabel('R^2');

title('Starvation: DMD Reconstruction Accuracy');

legend('Global R^2','Within-gene R^2', ...
       'Median gene-wise R^2', ...
       'Location','best');

xticks(1:maxModes);
grid on;


% RESULTS TABLE

resultsTable = table( ...
    (1:maxModes)', ...
    actualRanks, ...
    R2_global, ...
    R2_withinGene, ...
    R2_medianGene, ...
    'VariableNames', ...
    {'RequestedModes','ActualRank','GlobalR2', ...
     'WithinGeneR2','MedianGeneR2'});

disp(resultsTable);
