%Function to put NaN values to zero for easy parsing
%INPUT

%OUTPUT


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020



function [mu1,mu2, s1, s2, in] = update_nan_values(mu1,mu2, s1, s2, in)


    if(or(isnan(mu1),isnan(s1)))
        mu1=0;
        s1=0;
        in =0;
    end
    if(or(isnan(mu2),isnan(s2)))
        mu2=0;
        s2=0;
        in =0;
    end

end