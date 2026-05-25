%Function to sort GMM distribtions according to their means.
% INPUT
% t_GM_model_properties: Input trained  GM model
% OUTPUT
% GM_model_properties: Struct containing
%     NumComponents
%     AIC
%     BIC
%     Converged
%     NegativeLogLikelihood
%     Following vectors are sorted according to mean values in
%     ascending order.
%     mu
%     Sigma
%     ComponentProportion


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function GM_model_properties=sort_distributions(t_GM_model_properties)

    GM_model_properties.NumComponents= t_GM_model_properties.NumComponents;
    GM_model_properties.NumIterations= t_GM_model_properties.NumIterations;
    GM_model_properties.SharedCovariance= t_GM_model_properties.SharedCovariance;
    GM_model_properties.RegularizationValue = t_GM_model_properties.RegularizationValue;
    GM_model_properties.AIC= t_GM_model_properties.AIC;
    GM_model_properties.BIC= t_GM_model_properties.BIC;
    GM_model_properties.Converged= t_GM_model_properties.Converged;
    GM_model_properties.CovarianceType =     t_GM_model_properties.CovarianceType;
    GM_model_properties.NegativeLogLikelihood= t_GM_model_properties.NegativeLogLikelihood;

    if(GM_model_properties.SharedCovariance)
        %Co-variance is the same here 
        Sigma = ones( GM_model_properties.NumComponents,1)* (t_GM_model_properties.Sigma);
        T_table = table(t_GM_model_properties.mu,Sigma,t_GM_model_properties.ComponentProportion', 'VariableNames',{'mu','Sigma','ComponentProportion'});
    else
        T_table = table(t_GM_model_properties.mu, t_GM_model_properties.Sigma(:,:)',t_GM_model_properties.ComponentProportion', 'VariableNames',{'mu','Sigma','ComponentProportion'});
    end
    T_ = sortrows(T_table,'mu','ascend');
    GM_model_properties.mu = T_.mu;
    GM_model_properties.Sigma = T_.Sigma;
    GM_model_properties.ComponentProportion = T_.ComponentProportion;

end
