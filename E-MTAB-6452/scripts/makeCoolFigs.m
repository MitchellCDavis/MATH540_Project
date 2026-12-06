%% load data

dataSample = normalizedCounts(:, 1:5);
dataControl = normalizedCounts(:, 6:end);

sampleColHours = [6, 15, 30, 72, 120];
controlColHours = [6, 30, 120];

sampleResuts = geneDMD(dataSample, sampleColHours);
controlResults = geneDMD(dataControl, controlColHours);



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

    for k = 1:r

        idx = find(dominantMode == k);

        [~,order] = sort(abs(Phi(idx,k)),'descend');

        n = min(15,length(order));

        idx = idx(order(1:n));

        geneTable = table( ...
            geneNames(idx), ...
            abs(Phi(idx,k)), ...
            'VariableNames',{'Gene','Loading'});

        fprintf('\n%s - MODE %d\n',condition,k);
        fprintf('Growth rate: %.5f / hour\n', ...
            results.growthRate(k));

        disp(geneTable);

    end

end

%%

