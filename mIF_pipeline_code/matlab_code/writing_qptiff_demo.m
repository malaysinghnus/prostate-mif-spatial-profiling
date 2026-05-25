%Demo script to show use of write_QPTIFF_with_phenotype()
% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


path_to_qptiff='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\1023_17_S2_PDL1_20x\1023_17_S2_PDL1_20x.qptiff';
outputpathname='E:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\1023_17_S2_PDL1_20x\output\1023_17_S2_PDL1_20x_qupath_phenotype.qptiff';
kit_name ='pd-l1';

%Generate/Load DAPI Mask


phenotype_binary_mask{1} = false(size(DAPI_mask)); %Now generate the phenotype mask here  on the fly or read from file.
phenotype_binary_mask{2} = DAPI_mask;
%Add more by phenotype_binary_mask{3},phenotype_binary_mask{4}, and so on

phenotype_name{1} ='Phenotype 1';
phenotype_name{2} ='all_nuclei';
%Add more by phenotype_name{3},phenotype_name{4}, and so on


fprintf('Saving QPTIFF phenotype visualization \n');
tStart_write = tic;
write_QPTIFF_with_phenotype(outputpathname, qptiff_name, phenotype_binary_mask, phenotype_name,kit_name);
tEnd_write = toc(tStart_write);

fprintf('Time taken to write  n channel QPTIFF %d hours %d minutes and %2.2f seconds \n', floor(tEnd_write/3600),floor(rem(tEnd_write,3600)/60), rem(tEnd_write,60));
