%% Interpolate to 6 hr chunks 

workingData = normalizedCounts; %change this if you saved norm counts and load a mat or something


sampleColHours = [6, 15, 30, 72, 120];
controlColHours = [6, 30, 120];
interpSampleHours = 6:6:120;
interpControlHours = 6:6:120;

sampleData = workingData(:, 1:5);
interpSampleData = interp1(sampleColHours, sampleData', ...
    interpSampleHours, 'cubic')';
interpSampleHeaders = compose('%d hr', interpSampleHours);

controlData = workingData(:, 6:8);
interpControlData = interp1(controlColHours, controlData', ...
    interpControlHours, 'cubic')';
interpControlHeaders = compose('%d hr', interpControlHours);


disp(size(interpSampleData));

%% Compute DMD SKELETON (NOT COMPLETE)


X = interpSampleData(:, 1:end-1);
Xprime = interpSampleData(:, 2:end);

%compute singular values of sampleData
[U, S, V] = svd(X);

Sinv = inv(S);
Atilde = U'*Xprime*V*Sinv;
[W,eigs] = eig(Atilde);
Phi = X2*V*inv(S)*W; %COLS OF PHI ARE DMD MODES!!!

