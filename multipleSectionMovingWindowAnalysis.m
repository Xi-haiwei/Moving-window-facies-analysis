% Code for Moving window analysis of cyclic vertical facies successions
% Started by Peter Burgess, University of Liverpool
% Updated by Haiwei Xi, China National Offshore Oil Corporate (CNOOC), DEC/2026
% See Xi et al., 2026 for more details
% https://doi.org/10.2110/jsr.2025.115 

close all
clear all;
clc;


sectionFolder = fullfile("sectionData", "Synthetic");
files = dir(fullfile(sectionFolder, "*.txt"));
numberOfSects = length(files);
summaryMetricsAllSections = zeros(numberOfSects, 4);
data.plot=1; %Boolean flag to plot results 
data.colorMapLoaded=0;

for j = 1: numberOfSects
    
    %load section data and colormap
    data.loaded = 0;    % Boolean flag to show if data loaded or not; if not, subsequent functions disabled
    data.sectionName = '';
    data.faciesCodes = zeros(1,1);
    data.faciesThick = zeros(1,1);
    data.sectLength = 0.0;
    data.maxNumbOfFacies = 0;
    data.sectionMean = 0.0;
    
   
    % load input facies and thickness data 
    sectionFpath = "sectionData\Synthetic\";
    sectionFname = files(j).name;  
    dataFileNameAndPath = strcat(sectionFpath, sectionFname);
    [data, data.loaded] = loadSectionData(data, dataFileNameAndPath);

    
    % calculate TP matrix and facies frequency distribution     
    if data.loaded && ~contains(sectionFname, 'ColourMap')
        [markovOrderMetric, oneOffsetMValueDiagCheck] = calculateTPMatrixAndOrderMetric(data.faciesCodes);
        fprintf('Section gives m statistic %5.4f and one-offset diagonal check %5.4f\n', markovOrderMetric, oneOffsetMValueDiagCheck);
        data.faciesCodes = calculateMostCyclicaFaciesOrder(data); % 1 is plot flag, so plot the results

      minWindowSize = 4;
      maxWindowSize = numel(data.faciesCodes);
      fprintf("Calculating moving window order for window size from %d to %d ...", minWindowSize, maxWindowSize)
      [Pm_all ,DCI_all] = movingWindowAnalysisIterations(data, minWindowSize, maxWindowSize);
      fprintf("done\n")

      % Calculate the  final summary metrics
      DCI_cutoff=0.1;
      summaryMetricsAllSections(j,1:2) = [data.sectLength, data.sectionMean]; %section length of facies units and mean unit thickness (m)
      summaryMetricsAllSections(j,3:4) = calculateSummaryMetric(Pm_all,DCI_all,maxWindowSize,DCI_cutoff); %Pc and Pa
      if data.plot==1
          plotNewMovingWindowAnalysisNew(Pm_all,DCI_all,minWindowSize,maxWindowSize,data,DCI_cutoff); %plot vertical section and p-triangle
          f1=gcf;
          close(f1);
      end
    end
end

fileName = strcat("results\summaryMetricsAllSections.mat");
% save (fileName,"summaryMetricsAllSections")
 summaryMetricsAllSections

function [PmMatrix, DCIMatrix] = movingWindowAnalysisIterations(data, minWindowSize, maxWindowSize)

    % initialise results matrices
    PmMatrix = NaN(maxWindowSize,maxWindowSize-minWindowSize+1);
    DCIMatrix = NaN(maxWindowSize,maxWindowSize-minWindowSize+1);
    
    tic;
    % now loop through all window sizes
    for windowSize=minWindowSize:maxWindowSize
      for startX=1:maxWindowSize-windowSize+1
    
          %select the sub-section data
          endX=windowSize+startX-1;
          data2 = data;
          data2.faciesCodes = data2.faciesCodes(startX:endX);
          data2.faciesThick = data.faciesThick(startX:endX);
          numOfFaciesInWindow = size(unique(data2.faciesCodes(:)),1);
          if numOfFaciesInWindow > 3 % only calculate it if there are at least 4 facies
              [PmMatrix(windowSize,startX), DCIMatrix(windowSize,startX)] = calculatePvalueforRandomModels(data2);
          end
      end
    end
    toc;
end

function summaryMetrics = calculateSummaryMetric(Pm_all,DCI_all,maxWindowSize,DCI_cutoff)

    %calculate P score for the original/unshuffled section
    Pm_count=0;
    total_point=0;
    total_window_MC=0; %total number of resolvable windows that the MC method work properly
    
    totalPossibleWindow=(maxWindowSize-3)*(maxWindowSize-2)/2;
    minWindowSize=find(~isnan(Pm_all),1,'first');%number of total different facies
    %maxWindowSize=(sectLength-2)*(sectLength-3)/2;

    for y=minWindowSize:size(Pm_all,1) %this is window size
        for x=1:size(Pm_all,1)+1-y %this is stratigraphic position
            if ~isnan(Pm_all(y,x)) %not alternatig strata
                if DCI_all(y,x)>=DCI_cutoff

                    if Pm_all(y,x)<=0.01 %very strong evidence for order
                        Pm_count=Pm_count+1;
                    end
                   total_window_MC=total_window_MC+1;
                end
                 total_point=total_point+1; %a meaningful window with >4 different facies
            end

        end
    end
    Pc = Pm_count / total_window_MC;
    Pa = total_point / totalPossibleWindow;
    summaryMetrics = [Pc,Pa];
end

function [markovPValueSum,continuityIndex] = calculatePvalueforRandomModels( data)

    maxIterations = 1000;
    numberOfSwaps = data.sectLength;
    
    % Calculate and output the order metric for the entire data succession
    [markovOrderMetric, ~] = calculateTPMatrixAndOrderMetric(data.faciesCodes); 
   
    % Now calculate the metrics for many iterations of a random model. Shuffle the observed section and calculate the facies and thickness order metrics each time
    for j = 1:maxIterations
        if data.maxNumbOfFacies > 3
            [shuffledFacies, ~] = shuffleSectionNoSameTransitions(data.faciesCodes, data.faciesThick, numberOfSwaps);
            multiMarkovOrderMetricDataShuffled(j) = calculateTPMatrixAndOrderMetric(shuffledFacies); 
        end
    end
    
    if data.maxNumbOfFacies > 3       
        bins = 0:0.01:1.00; % because 0<m<=1
        multiMarkovOrderMetricDataShuffledHistData=histc(multiMarkovOrderMetricDataShuffled, bins) / maxIterations; % Calculate frequency bins with histc but / by iterations to give relative freq
        if markovOrderMetric<0.01
            markovPValueSum=1;
        else
            markovPValueSum = sum(multiMarkovOrderMetricDataShuffledHistData(int16(markovOrderMetric*100:length(bins)))); % area under curve from m to max m value 1
        end
        continuityIndex=numel(unique(multiMarkovOrderMetricDataShuffled)) / numel(multiMarkovOrderMetricDataShuffled);%continuity_index
    end
end

function [data, success] = loadSectionData(data, dataFileNameAndPath)
    
    data.sectionName = dataFileNameAndPath;
    data.faciesCodes = zeros(1,1);
    data.thick = zeros(1,1);
    data.sectLength = 0.0;
    j = uint32(0);
    success = 1; % Assume loading will go ok, and reset to false below if not...

    % Read section data, thickness and facies
    if exist(dataFileNameAndPath, 'file')
        dataIn = load(dataFileNameAndPath);
        data.faciesThick = dataIn(:,1);
        data.faciesCodes = dataIn(:,2);
    end

    % Calculate the basic stats on the dataFacies array
    data.sectLength = max(size(data.faciesCodes));
    data.maxNumbOfFacies =max(data.faciesCodes);
    data.sectionMean = mean(data.faciesThick);

    % %load colormap
    if data.plot==1 &&data.colorMapLoaded==0
        fid = fopen(dataFileNameAndPath);

        file = textscan(fid, '%u8 %f %f %f %s');

        % Extract facies names, numeric codes and RGB colours from data input file as a cell array
        %data.faciesNames = file {5}(); % Because the 5th element in each row of the litho col file should be the facies name
        data.faciesNumbers = file {1}; % And the original faceis code is in 1st elemnt in each row - particularly important for optimal cycle analysis
        data.faciesColours = zeros(length(data.faciesNumbers),4); % Dimension colours matrix based on number of facies read from file
        for k=1:4
            data.faciesColours(:,k)= double(file{k}());
        end
        data.colorMapLoaded=1;
    end

    fprintf('Loaded vertical section data from %s\nFor %d units, total %d facies, mean unit thickness %4.3f m\n', dataFileNameAndPath, data.sectLength, data.maxNumbOfFacies, data.sectionMean);
end

function [markovOrderMetric, oneOffsetMValueDiagCheck] = calculateTPMatrixAndOrderMetric(faciesCodes)

    % find the number of elements in the succession. NB size returns both
    % matrix dimensions so max ensures nz is the biggest which should be
    % the length of the section
    nz = max(size(faciesCodes));
    
    % Find the maximum facies code used in the facies succession - this is the
    % size for both dimensions of the TP matrix which can now be defined
    nFacies = max(faciesCodes);
    
    m = 0; % number of transitions, not really needed but never mind
    TFMatrix = zeros(nFacies, nFacies);
    TPMatrix = zeros(nFacies, nFacies);
    TPMultiplierMatrix = zeros(nFacies, nFacies);
    
    % populate the multiplier matrix with value 10 on the 1-offset diagonal
    % - where the max p values will be for ABCDE strata
    for i = 1:nFacies-1
        TPMultiplierMatrix(i,i+1) = 10.0;
    end
    TPMultiplierMatrix(nFacies,1) = 10.0; % Complete the diagonal with the "wraparound" position in the matrix corner
    
    % Now loop through the elements in the succession and for each different facies from-to transition,
    % increment the appropriate cell in the matrix
    for i =1 : nz-1
        fromFacies = faciesCodes(i);
        toFacies = faciesCodes(i+1);
        % mark transitions between different facies
        if fromFacies > 0 && toFacies > 0 && fromFacies ~= toFacies % Make sure facies codes are not zero because zero values would record an error
            TFMatrix(fromFacies, toFacies) = TFMatrix(fromFacies, toFacies) + 1; % increment the appropriate value in the tp matrix
            m = m + 1;
        end     
    end

    % Now calculate the transition probability matrix from the transition frequency matrix
    rowSums=sum(TFMatrix,2); % Calculates the sum of each row in TF matrix and stores as vector rowSums
    for k=1:nFacies
        for j=1:nFacies
            if rowSums(k) > 0 % if rowsum > 0 divide TF value by row sum to get transition probability
                TPMatrix(k,j)=TFMatrix(k,j) / rowSums(k);
            else
                TPMatrix(k,j) = 0;
            end
        end
    end
    
    % Now calculate the Markov order metrics

    % Calculate the metric for the maximum diagonal
    diagMetric = zeros(1,nFacies-1);
    diagMetricMultiplied = zeros(1,nFacies-1);
    TPMatrixMultiplied = TPMultiplierMatrix .* TPMatrix;
    
    % Now loop through each offset diagonal in the matrix and calculate the
    % mean of the cell values in the diagonal
    % Also do this for the version of the TP matrix with a *10 weighted one-offset diagonal
    for j=1:nFacies-1
    
        diagMetric(j) = (sum(diag(TPMatrix,j)) + sum(diag(TPMatrix,-(nFacies-j))) )/ nFacies; % calculate a mean for the jth FULL diagonal in the matrix
        diagMetricMultiplied(j) = (sum(diag(TPMatrixMultiplied,j)) + sum(diag(TPMatrixMultiplied,-(nFacies-j))) )/ nFacies; % Also calculate a mean based on the weighted one-offset diagonal
    end
    
    markovOrderMetric = max(diagMetric)- min(diagMetric);
    oneOffsetMValueDiagCheck = max(diagMetricMultiplied)- min(diagMetricMultiplied);
end

function [shuffledFacies, shuffledThick] = shuffleSectionNoSameTransitions(sectFacies, sectThick, totalSwaps)
% function to shuffle the facies and thickness succession to ensure a random configuration, and assuring no adjacent same facies occurrences in final section
% NB only works if more than three distinct facies in the section because not possible to avoid adjacent facies occurrences with fewer

    % Make copies of the original data in new arrays that will be used to
    % store the shuffled sections
    shuffledFacies = sectFacies;
    shuffledThick = sectThick;
    n = uint16(max(size(shuffledFacies)));
    j = 0;
    infiniteStopCount = 0;
    
    while j < totalSwaps && infiniteStopCount < 1000000
        
        % Select two unit numbers randomly to be swapped
        unit1 = uint16((rand * (n-1)) + 1);
        unit2 = uint16((rand * (n-1)) + 1);
        
        % Need to check above and below for both positions that swapping will not put same
        % facies adjacent to one another and cause a transition to self
        swapFacies1 = shuffledFacies(unit1);
        %swapThick1 = shuffledThick(unit1); %added by Haiwei to avoid swaping of zero thickness subaerial layer 
        if unit1 > 1 swapFacies1Below = shuffledFacies(unit1-1); else swapFacies1Below = 0;end
        if unit1 < n swapFacies1Above = shuffledFacies(unit1+1); else swapFacies1Above = 0;end
        
        swapFacies2 = shuffledFacies(unit2);
        %swapThick2 = shuffledThick(unit2); %added by Haiwei to avoid swaping of zero thickness subaerial layer 
        if unit2 > 1 swapFacies2Below = shuffledFacies(unit2-1); else swapFacies2Below = 0;end
        if unit2 < n swapFacies2Above = shuffledFacies(unit2+1); else swapFacies2Above = 0;end
        
        % So compare facies in their new positions with the facies above and below and
        % only swap and increment loop counter if NOT the same...
        if swapFacies1Below ~= swapFacies2 && swapFacies1Above ~= swapFacies2 && swapFacies2Below ~= swapFacies1 && swapFacies2Above ~= swapFacies1 %&& swapFacies1<5 && swapFacies2<5
            
            %Swap the facies
            temp = shuffledFacies(unit1);
            shuffledFacies(unit1) = shuffledFacies(unit2);
            shuffledFacies(unit2) = temp;

            %Swap the thicknesses
            temp = shuffledThick(unit1);
            shuffledThick(unit1) = shuffledThick(unit2);
            shuffledThick(unit2) = temp;

            j = j + 1;
        end
        
        infiniteStopCount = infiniteStopCount + 1;
    end
end

function bestFaciesOrder = calculateMostCyclicaFaciesOrder(data) % 1 is plot flag, so plot the results

    results.testFaciesSect = 0; % results is passed to the functions below and returned full of results, but needs to be created here to be passed
   
    % Calculate the basic stats on the dataFacies array
    sectionLength = max(size(data.faciesCodes));
    maxNumbOfFacies = length(data.faciesCodes);
    
    % Calculate the various statistics returned from the function for each facies code permutation
    results = calcStatsForEachFaciesOrderPermutation(data, sectionLength, results); 
   
    % Now loop again to find and record all of the permutations and resulting strat sections that gave the maximum or minimum m and diag values found above
    % and record various information about each permutation
    bestFaciesOrder = findBestFaciesOrder(results);

    % % Now finally, compare the first optimally coded section with random shuffled sections to see if the m value gives any evidence of an orderd succession
    % maxIterations = 1000;
    % numberOfSwaps = data.sectLength;
    % 
    % % Calculate and output the order metric for the first best diagonal optimally coded succession
    % [markovOrderMetric, ~] = calculateTPMatrixAndOrderMetric(bestFaciesOrder); 
    % 
    % % Now calculate the metrics for many iterations of a random model. Shuffle the observed section and calculate the order metric and DW stat each time
    % for j = 1:maxIterations
    %     [shuffledFacies, ~] = shuffleSectionNoSameTransitions(data.faciesCodes, data.faciesThick, numberOfSwaps);
    %     multiMarkovOrderMetricDataShuffled(j) = calculateTPMatrixAndOrderMetric(shuffledFacies); % note the zero is the TP matrix plot flag, set to false so no plot
    % end
    % 
    % bins1 = 0:0.01:1.00; % because 0<m<=1
    % bins2 = 0:0.02:1.00; % because 0<m<=1
    % multiMarkovOrderMetricDataShuffledHistData1=histc(multiMarkovOrderMetricDataShuffled, bins1) / maxIterations; % Calculate frequency bins with histc but / by iterations to give relative freq
    % if markovOrderMetric>0.01
    %     markovPValueSum = sum(multiMarkovOrderMetricDataShuffledHistData1(int16(markovOrderMetric*100:length(bins1)))); % area under curve from m to max m value 1
    % else
    %     markovPValueSum = sum(multiMarkovOrderMetricDataShuffledHistData1(int16(0.01*100:length(bins1)))); %when m is too close to 0
    % end
end

% function [markovOrderMetricTest, oneOffsetDiagCheck, markovDiagProduct, maxMarkov, minMarkov, maxDiag, maxMarkovDiagProduct] = calcStatsForEachFaciesOrderPermutation(data, permsCount, sectionLength, allFaciesCombos)
function results = calcStatsForEachFaciesOrderPermutation(data, sectionLength, results)
    
    % Create a matrix containing the facies codes in all possible orders
    % allFaciesCombos should contain all the possible ways the n facies classes read in can be positioned in the TP matrix
    % In other words, a permutation 5 1 2 3 4 means that facies 1 is coded as facies 5 so that it positioned in row 5 of the TP matrix for this permutation
    results.allFaciesCombos = perms(1:max(data.faciesCodes));
    results.permsCount = length(results.allFaciesCombos);

    % So this function needs to make a strat section in testFaciesSect using the facies coding in each row of the matrix and calculate the markov statistic for each testFaciesSect
    % Define the necessary variables to make a test section and record markov results from each test section. Pass this structure to the calculation functions
    results.testFaciesSect = zeros(1, sectionLength); % the facies section input but will contain facies coding from a single permutation
    results.markovOrderMetricTest = zeros(1,results.permsCount); 
    results.oneOffsetDiagCheck = zeros(1,results.permsCount);
    results.markovDiagProduct = zeros(1,results.permsCount);
    results.maxMarkov = 0.0;
    results.minMarkov = 1000.0; % Max value is 1.0, so all values should be less than this, so good start value to find minimum
    results.maxDiag = 0.0;
    results.maxMarkovDiagProduct = 0.0;

    % Set variables to monitor the progress of the calculation
    progressCount = 0;
    progressIndicator = results.permsCount / 100.0;
    fprintf('Calculating M stats for %d permutations, * every %d iterations...\n', results.permsCount, progressIndicator);
    % Print a string of * symbols length permsCount as a marker for the * progress indicator printed below in the main calculation loop
    for j = 1:100.0
        fprintf('*');
    end
    fprintf('Done\n');
    
    % Loop through all of the facies coding permutations, code the vertical succession for each, and find the minimum, maximum m statistics, plus the max m-diagonal product
    for j = 1:results.permsCount

        % Make a vertical succession with each facies occurrence coded according to the facies coding in permutation j, not the original coding
        for k =1:sectionLength
            oneFacies = data.faciesCodes(k);
            results.testFaciesSect(k) = results.allFaciesCombos(j, oneFacies); % Swap the original facies code from the data section with a substitute code from permutation j
        end

        % Calculate the markov statistic and the one offset diagonal for this permutation
        [results.markovOrderMetricTest(j), results.oneOffsetDiagCheck(j)] = calculateTPMatrixAndOrderMetric(results.testFaciesSect);
        results.markovDiagProduct(j) = results.markovOrderMetricTest(j) * results.oneOffsetDiagCheck(j);

        % if the result is the highest markov stat yet, remember it
        if results.markovOrderMetricTest(j) >= results.maxMarkov
            results.maxMarkov = results.markovOrderMetricTest(j);
        end

        if results.oneOffsetDiagCheck(j) >= results.maxDiag
            results.maxDiag = results.oneOffsetDiagCheck(j);
        end

        if results.markovDiagProduct(j) >= results.maxMarkovDiagProduct
            results.maxMarkovDiagProduct = results.markovDiagProduct(j);
        end

        % if the result is the lowest markov stat yet, remember it 
        if results.markovOrderMetricTest(j) <= results.minMarkov
            results.minMarkov = results.markovOrderMetricTest(j);
        end
        
        
        % Output a progress indicator - useful for calculations with more permutations so that the user can see how far the calculation has got
        progressCount = progressCount + 1;
        if progressCount == progressIndicator
            fprintf('*');
            progressCount = 0;
        end
    end
end

function bestFaciesOrder = findBestFaciesOrder(results)

    for j = 1:results.permsCount
       if single(results.markovOrderMetricTest(j)) >= single(results.maxMarkov)
            % bestFaciesOrder = results.allFaciesCombos(j,:); % record the facies code permutation
            bestFaciesOrder = results.testFaciesSect;
        end
    end
end


 function plotNewMovingWindowAnalysisNew(Pm_all,DCI_all,minWindowSize,maxWindowSize,data,cutoff)
        figure('Visible','on','Position',[121   152   702   577]);
        fontSize=13;
      
        
      

       

        %plot observed section
        subplot('Position',[0.1 0.1 0.135 0.85]);
        
        hold on
        cumThick = 0;
     
        for j = 1:maxWindowSize
            fCode = data.faciesCodes(j);
            if fCode>=17
                xco = [0,fCode];
                yco = [cumThick,cumThick];
                faciesCol = [data.faciesColours(fCode,2) data.faciesColours(fCode,3) data.faciesColours(fCode,4)];
                line(xco, yco,'LineWidth',1, 'color',  faciesCol,'LineStyle','-');
            else
                yco = [cumThick, cumThick, cumThick + data.faciesThick(j), cumThick + data.faciesThick(j)];
                xco = [0, data.faciesCodes(j), data.faciesCodes(j), 0];
                faciesCol = [data.faciesColours(fCode,2) data.faciesColours(fCode,3) data.faciesColours(fCode,4)];
                patch(xco, yco, faciesCol,'EdgeColor','none');
                cumThick = cumThick + data.faciesThick(j);
            end
        end
        grid on;
        ax=gca;
        % set(gca,'fontsize',fontSize)

        xlim([0 data.maxNumbOfFacies])
        yLimits=ax.YLim;
        set(gca,'fontsize',fontSize,'Xdir','normal')

        set(gca,'Layer','top');
        xlabel('Facies code');
        ylabel('Thickness (m)');
        %set(gca,'XTick', 1:(data.maxNumbOfFacies),'XTickLabel', data.faciesNames, 'TickDir', 'out')% 'XTickLabelRotation',90);
        set(gca,'XTick', 1:(data.maxNumbOfFacies), 'TickDir', 'out')% 'XTickLabelRotation',90);
        hold off;




        %plot moving window analysis results
        subplot('Position',[0.37 0.1 0.6 0.85]);
          faciesThick=data.faciesThick;
        cumfaciesThick=cumsum(faciesThick);


        for x=minWindowSize:maxWindowSize %window size;

            for y=1:maxWindowSize-minWindowSize+1  %window position

                %yco = [matrixBottYco+((j-0.5)*TPCellSize) matrixBottYco+((j-0.5)*TPCellSize) matrixBottYco+((j+0.5)*TPCellSize) matrixBottYco+((j+0.5)*TPCellSize)];
                if ~isnan(Pm_all(x,y))
                    xco=[x-0.5, x-0.5,x+0.5,x+0.5]; %window size;
                    %xco = [x-0.5, x+0.5, x+0.5, x-0.5];

                    sectionBase=cumfaciesThick(y)-faciesThick(y);
                    sectionTop=cumfaciesThick(x+y-1);
                    sectionMidPoint=(sectionBase+sectionTop)/2;

                    patchHeight=faciesThick(x+y-1)/2+faciesThick(y)/2;


                    yco=[sectionMidPoint-patchHeight,sectionMidPoint+patchHeight,sectionMidPoint+patchHeight,sectionMidPoint-patchHeight];
                    %yco =[cumfaciesThick(x)/2-faciesThick(x)/2,cumfaciesThick(x)/2,cumfaciesThick(x)/2,cumfaciesThick(x)/2-faciesThick(x)/2];

                    %yco=[(y+maxWindowSize)*0.5+(x-maxWindowSize)*0.25-0.25,(y+maxWindowSize)*0.5+(x-maxWindowSize)*0.25+0.25,(y+maxWindowSize)*0.5+(x-maxWindowSize)*0.25+0.25,(y+maxWindowSize)*0.5+(x-maxWindowSize)*0.25-0.25];
                    %col=round(Pm_all(y,x)*(255-170)+1);
                    %colVect =cmap(col,:);

                    %determine color according to the p value
                    if Pm_all(x,y)<=0.01 %strong evidence for significant facies order, green color
                        colVect = [0.6+Pm_all(x,y)*4,0.99,0.35+7.6*Pm_all(x,y)];%from dark green when P=0 to pale green when P=0.05
                        %colVect = [0.64,0.99,0.45];
                    elseif Pm_all(x,y)>0.01 && Pm_all(x,y)<=0.1 %moderate evidence for significant facies order, yellow color
                        colVect = [0.99,0.99,0.8-Pm_all(x,y)*4]; %from pale yellow when P=0.05 to dark yellow when P=0.1
                        %colVect = [0.99,0.99,0.6];
                    else %weak or no evidence for significant facies order, red color
                        colVect = [0.90, 0.53-Pm_all(x,y)*0.2, 0.51-Pm_all(x,y)*0.2]; %from pale red when P=0.1 to dark red when P=1
                        %colVect = [0.90, 0.4, 0.4]; 
                    end

                    %determine transparency according to window confidence level
                    if DCI_all(x,y)>=cutoff
                        alpha=1;
                        % elseif windowConfidence_all(x,y)<0.6 && windowConfidence_all(x,y)>=0.5
                        %     alpha=0.8;
                    else
                        alpha=0;
                    end

                    patch(xco, yco, colVect,'EdgeColor',[0.75,0.75,0.75],'LineWidth',0.1,'FaceAlpha',alpha);
                end
            end
        end


        %surf(Pm_all)
        %view(90, -90)
        xlabel('Window size in facies units')
        ylabel('Window center point (m)')
        ylim(yLimits)
        xlim([0,ceil(maxWindowSize/10)*10])
        %axis([0.5,maxWindowSize-minWindowSize+1.5,minWindowSize-0.5,maxWindowSize-0.5])
        set(gca,'fontsize',fontSize)
        %caxis([0,1])
        % clb = colorbar;
        % clb.Label.String = 'P value';
        % clb.Label.FontSize = 14;

       

    end
