clear all; close all; clc;

tStart_all = tic;



prediction_name_list{1} = 'HE_G3';
prediction_name_list{2} = 'HE_G4';
prediction_name_list{3} = 'HE_G5';
prediction_name_list{4} = 'HE_Normal';
prediction_name_list{5} = 'HE_Stroma';
prediction_name_list{6} = 'HE_Unknown';

%Statistical analysis across grading within a given region
batch_list =[0];


for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
    prediction_name = prediction_name_list{prediction_index};
    fprintf('Processing %s\n',prediction_name);
    
    
    
    threshold_type = 'mu_3sigma_moderate';
    run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_moderate_prediction\',threshold_type,batch_list,prediction_name);
% 
%     threshold_type = 'mu_3sigma_strong';
%     run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_mu_3sigma_strong_prediction\',threshold_type,batch_list,prediction_name);
% 
%     threshold_type = 'rosin_non_zero';
%     run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210328_TopHat_rosin_non_zero_prediction\',threshold_type,batch_list,prediction_name);
%     
%     
%     threshold_type = 'manual_gmm';
%     run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_Manual_GMM_prediction\',threshold_type,batch_list,prediction_name);
%     
%     threshold_type = 'mu_3sigma';
%     run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_mu_3sigma_prediction\',threshold_type,batch_list,prediction_name);
%     
%     threshold_type = 'moments_tri_first_non_zero';
%     run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_tri_first_non_zero_prediction\',threshold_type,batch_list,prediction_name);
%     
%     threshold_type = 'moments';
%     run_consolidated_analysis_prediction_metastasis_recurrence('Z:\Malay_workspace\codes\Multiplex_Ultivue\grading_wise_analysis\20210427_TopHat_moments_prediction\',threshold_type,batch_list,prediction_name);
    
end


tEnd = toc(tStart_all);
fprintf('\nAll done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));