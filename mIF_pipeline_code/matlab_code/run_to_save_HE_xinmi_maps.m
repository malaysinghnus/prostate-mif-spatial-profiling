clear all; close all; clc;

tStart_all = tic;


 for batch_id =1:3

     pattern=define_slide_list(batch_id,'PD1'); %All patients
     run_to_save_all_kit_thumbnail_HE_xinmi_maps(batch_id, pattern);

 end

 tEnd = toc(tStart_all);
fprintf('\nAll done in %d hours %d minutes and %2.2f seconds\n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60));

