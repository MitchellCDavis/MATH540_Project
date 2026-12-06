function results = geneDMD(data, time, selRank)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Interpolates samples x time-points data onto a uniform
% n-hour grid using PCHIP and performs exact DMD.
%
% INPUTS:
%   data - the gene data (genes x time points)
%   time - time values for each timepoint
%
% OUTPUTS:
%   results - structure containing DMD results
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% hyperparams (can be edited to change the DMD settings)
timeSteps = 6; % 6 hour time steps
maximumRank = selRank; % rank <= 4
growdecayThresh = 1e-6; % threshold used to determine classification of a growth rate

% simple input validation (feel free to change/remove if it causes issues)
if (size(time, 1) == 1)
    time = time(:)'; % transposes to make the time values a column matrix (makes code easier later)
end
if size(data,2) ~= length(time)
    error('A time value must be given for each time step');
end
if any(diff(time) <= 0)
    error('Time points may be out of order...');
end

timeInterp = time(1):timeSteps:time(end); % generates a vector of n-hour separated times

% interpolates the time steps (using pchip) to generate a longer time value array
dataInterp = zeros(size(data,1),length(timeInterp));
for i = 1:size(data,1)
    dataInterp(i,:) = interp1(time, data(i,:), timeInterp, 'pchip');
end

% creates the DMD snapshots (X -> x1:xn-1, Y -> x2:xn)
X = dataInterp(:,1:end-1);
Y = dataInterp(:,2:end);

% runs SVD (on X) and extracts the important values
[U,S,V] = svd(X,'econ'); % faster version due to our data's size
sigmas = diag(S);
tol = max(size(X)) * eps(max(sigmas));
numericalRank = sum(sigmas > tol);

% selects the truncated DMD rank and corresponding SVD vectors
r = min(maximumRank, numericalRank); % rank to reduce to
U_r = U(:,1:r);
S_r = S(1:r,1:r);
V_r = V(:,1:r);

% computes the reduced-order DMD operator and its eigendecomposition
Atilde = U_r' * Y * V_r / S_r;
[eigenvecs, eigenvals] = eig(Atilde);
lambda = diag(eigenvals);

% calculates the exact DMD modes (by mapping back to the original dataspace)
Phi = Y * V_r / S_r * eigenvecs;

% calculates the eigenvalues of the reduced data (by converting the discrete values to a continious space)
dt = timeSteps;
omega = log(lambda) / dt; % creates a real and imaginary component

% computes modal growth rates, frequencies, and characteristic timescales
growthRate = real(omega);
frequency = imag(omega)/(2*pi);
timeScale = inf(r,1);
idx = abs(growthRate) > 1e-12;
timeScale(idx) = 1 ./ abs(growthRate(idx));

% determines the modol amplitudes (i.e. data importance)
x1 = dataInterp(:,1);
amplitudes = Phi \ x1;

% extracts the temporal dynamics (for )
tDMD = 0:dt:(size(dataInterp,2)-2)*dt;
dynamics = zeros(r,length(tDMD));
for k = 1:r
    dynamics(k,:) = amplitudes(k) .* exp(omega(k).*tDMD);
end

% clasifies the modes into a string representation (for ease of reading output)
modeType = strings(r,1);
for k = 1:r
    if growthRate(k) < -growdecayThresh
        modeType(k) = "Decaying";
    elseif growthRate(k) > growdecayThresh
        modeType(k) = "Growing";
    else
        modeType(k) = "Sustained";
    end
end

%  creates a struct to return the results in
results.rank = r;
results.timeVec = timeInterp;
results.dataInterp = dataInterp;

results.dmdEigs = lambda;
results.dmdContiniousEigs = omega;
results.modes = Phi;
results.growthRate = growthRate;
results.modeType = modeType;

% there may not be useful but they are here if we decide we want to use them
results.dataAmps = amplitudes; % this is the initial data importance
results.dataDynamics = dynamics; % this is how the amplitude changes
results.frequency = frequency; % may not be useful but it was simple to extract
results.timeScale = timeScale; % stores the rate at which each amplitude changes

end
