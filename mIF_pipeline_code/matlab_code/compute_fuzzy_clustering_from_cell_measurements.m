% GMM Outlier detection package is the application use for multiplex positive cell detection, classification and quantification.
%
% Copyright (C) 2020 Institute of Molecular and Cell Biology (IMCB) :
%   Dr. ONG KokHaur
%   61 Biopolis Drive
%   Proteos
%   Singapore 138673
%   Email: khong@imcb.a-star.edu.sg
% Wrapper version for use in phenotype detection
% All rights reserved, Malay Singh and Kok Haur Ong, A*STAR, IMCB-CMPL 2020

function fuzzy_thresholds= compute_fuzzy_clustering_from_cell_measurements(mean_cell_measurements)

    NumModel= 2;
    NumCluster = 3;
    outlier =0;
    %Please input your mean intensity cells in vector format
    [mu,sigma,proba, maxX]=funcEMGMM(mean_cell_measurements,NumModel);
    close all;
    outlier = (mu(1)+3*sigma(1));


    inputFuzziness = mean_cell_measurements(mean_cell_measurements > outlier);
    if(~isempty(inputFuzziness))
        [C,u,lut,H,R]=FastFCMeans(uint16(inputFuzziness),NumCluster); % perform Fuzzy membership computation

        [I,J] = find(lut == 1);

        fuzzy_thresholds.thrWeak1 = outlier;
        try
            fuzzy_thresholds.thrWeak2 = R(I(end));
        catch
            fuzzy_thresholds.thrWeak2 = outlier;
        end

        [I,J] = find(lut == 2);
        try
            fuzzy_thresholds.thrModerate1 = R(I(1));
        catch
            fuzzy_thresholds.thrModerate1 = outlier;
        end
        try
            fuzzy_thresholds.thrModerate2 = R(I(end));
        catch
            fuzzy_thresholds.thrModerate2 = outlier;
        end

        [I,J] = find(lut == 3);
        try
            fuzzy_thresholds.thrStrong1 = R(I(1));
        catch
            fuzzy_thresholds.thrStrong1 = outlier;
        end

        try
            fuzzy_thresholds.thrStrong2 = R(I(end));
        catch
            fuzzy_thresholds.thrStrong2 = outlier;
        end
    else
        fprintf('Empty  input after mu+3sigma operations\n');

        fuzzy_thresholds.thrWeak1 = outlier;
        fuzzy_thresholds.thrWeak2 = outlier;


        fuzzy_thresholds.thrModerate1 = outlier;
        fuzzy_thresholds.thrModerate2 = outlier;

        fuzzy_thresholds.thrStrong1 = outlier;
        fuzzy_thresholds.thrStrong2 = outlier;
    end
    
    close all;
end
