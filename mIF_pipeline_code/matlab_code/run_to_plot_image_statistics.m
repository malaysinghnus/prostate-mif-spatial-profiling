%Function to plot tissue image boundary thickness statistics.
% It is used after run_to_analyse_tissue_thickness()
% run_to_analyse_tissue_thickness() saved the statistics  to "xxx_c_masked_image_statistics.mat"
% Steps:
% 1) Read "xxx_c_masked_image_statistics.mat"
% 2) plot the area w.r.t. erosion/dilation
% INPUT:
% folder_path: path to individual slide scans sorted according to their ID
% kit_name: Name of Kit.  kit_name is used to define the VectraPolaris Object
% OUTPUT:
% The plot for global edge mask w.r.t erosion/dilation.

% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020


function run_to_plot_image_statistics(folder_path, kit_name)

    tStart = tic;
    %     ImageType= 'Multiplex';
    %     % kit_name = 'pd-l1';
    %     % folder_path = 'D:\codes\Multiplex_Ultivue\Prostate_PDL1_July_2019\';
    %     MagnificationIndex =3;
    path_list = dir(folder_path);

    for i=3:length(path_list)

        path_prefix = strcat(folder_path, path_list(i).name,filesep);
        slideID = path_list(i).name;

        P = path_prefix;

        fprintf('Plotting  Prostate %s all channels data in folder:\n %s\n' , kit_name, path_prefix);

        %Script by Laurent
        imds = imageDatastore(P,'FileExtensions', {'.qptiff'}) ;
        VPIO = VectraPolarisIO(imds.Files{1}) ;
        VPIO.Filters.Markers = VPIO.filter2marker(kit_name,VPIO.Filters.Name) ;

        x_index = [-15,-14,-13,-12,-11,-10,-9,-8,-7,-6,-5,-4,-3,-2,-1,1,2,3,4,5];


        masked_pixel_count_list = [];
        masked_mean_val_list = [];
        masked_mode_val_list = [];
        masked_median_val_list = [];
        masked_std_dev_val_list = [];
        masked_std_err_val_list = [];

        dapi_pixel_count_list = [];
        dapi_mean_val_list = [];
        dapi_mode_val_list = [];
        dapi_median_val_list = [];
        dapi_std_dev_val_list = [];
        dapi_std_err_val_list = [];


        all_pixel_count_list = [];
        all_mean_val_list = [];
        all_mode_val_list = [];
        all_median_val_list = [];
        all_std_dev_val_list = [];
        all_std_err_val_list = [];
        %         path_index = 1;

        for dilation_steps = x_index

            % tStart_iteration = tic;

            %
            % tStart_extract = tic;
            % [binary_patch_path,VPIO] = VPIO.patch_applyfunc_collapsed(tmppath,[256 256],@patch_extractor_using_global_mask_collapsed,parameters,strcat('Patch_extractor_using_global_mask_collapsed_',num2str(parameters.dilation_steps)));
            %
            % fprintf("\nProcessed mat files to \n%s\n",binary_patch_path);
            %
            % delete (binary_patch_path);
            %
            % tEnd_extract = toc(tStart_extract);
            % fprintf('Mask based pixel extraction done in %d hours %d minutes and %f seconds\n', floor(tEnd_extract/3600),floor(rem(tEnd_extract,3600)/60), rem(tEnd_extract,60));
            %
            % tStart_merge = tic;
            % [mat_file_path{path_index},VPIO] = VPIO.collate_extracted_blocks_from_mat_collapsed(tmppath,[256 256],parameters,strcat('Patch_extractor_using_global_mask_collapsed_',num2str(parameters.dilation_steps)));
            % fprintf("\nSaved mat files to \n %s\n",mat_file_path{path_index});
            %
            % tEnd_merge = toc(tStart_merge);
            % fprintf('Mat file merge done in %d hours %d minutes and %f seconds\n', floor(tEnd_merge/3600),floor(rem(tEnd_merge,3600)/60), rem(tEnd_merge,60));


            mat_file_path = strcat(path_prefix,filesep, 'Analysis_Patch_extractor_using_global_mask_collapsed_',num2str(dilation_steps),filesep,'Collapsed',filesep, VPIO.MetaData.SlideID{1},'_masked_image_statistics.mat');


            if isfile(mat_file_path)
                % File exists.


                load(mat_file_path,'masked_mean_val','masked_mode_val','masked_median_val' , 'masked_std_dev_val','masked_std_err_val');
                masked_mean_val_list= [masked_mean_val_list; masked_mean_val];
                masked_mode_val_list= [masked_mode_val_list; masked_mode_val];
                masked_median_val_list= [masked_median_val_list; masked_median_val];
                masked_std_dev_val_list= [masked_std_dev_val_list; masked_std_dev_val];
                masked_std_err_val_list= [masked_std_err_val_list; masked_std_err_val];

                load(mat_file_path,'dapi_mean_val','dapi_mode_val','dapi_median_val' , 'dapi_std_dev_val','dapi_std_err_val');
                dapi_mean_val_list= [dapi_mean_val_list; dapi_mean_val];
                dapi_mode_val_list= [dapi_mode_val_list; dapi_mode_val];
                dapi_median_val_list= [dapi_median_val_list; dapi_median_val];
                dapi_std_dev_val_list= [dapi_std_dev_val_list; dapi_std_dev_val];
                dapi_std_err_val_list= [dapi_std_err_val_list; dapi_std_err_val];



                load(mat_file_path,'all_mean_val','all_mode_val','all_median_val' , 'all_std_dev_val','all_std_err_val');
                all_mean_val_list= [all_mean_val_list; all_mean_val];
                all_mode_val_list= [all_mode_val_list; all_mode_val];
                all_median_val_list= [all_median_val_list; all_median_val];
                all_std_dev_val_list= [all_std_dev_val_list; all_std_dev_val];
                all_std_err_val_list= [all_std_err_val_list; all_std_err_val];

            else
                % File does not exist.
                fprintf('File %s not found. Exiting.\n', mat_file_path);
                return;
            end

            % path_index = path_index+1;
            %
            % tEnd_iteration = toc(tStart_iteration);
            % fprintf('One iteration is done in %d hours %d minutes and %f seconds\n', floor(tEnd_iteration/3600),floor(rem(tEnd_iteration,3600)/60), rem(tEnd_iteration,60));

        end


        close all;


        x_min = x_index(1)-1;
        x_max = max(x_index)*1.1;

        fig_mean=figure();
        y_min = 0.9*min([masked_mean_val_list(:);all_mean_val_list(:);dapi_mean_val_list(:)]);
        y_max = 1.1*max([masked_mean_val_list(:);all_mean_val_list(:);dapi_mean_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];

        %plot(x_index,mean_val_list,':k+','LineWidth',2,'MarkerSize',5); hold on;
        errorbar(x_index,masked_mean_val_list,masked_std_err_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        errorbar(x_index,all_mean_val_list,all_std_err_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        errorbar(x_index,dapi_mean_val_list,all_std_err_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Mean Pixel Intensity');
        title(strcat('Mean Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_mean, '-djpeg',strcat(path_prefix,filesep,slideID,'_mean_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;

        fig_median=figure();
        y_min = 0.9*min([masked_median_val_list(:);all_median_val_list(:);dapi_median_val_list(:)]);
        y_max = 1.1*max([masked_median_val_list(:);all_median_val_list(:);dapi_median_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];

        plot(x_index,masked_median_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_median_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_median_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Median Pixel Intensity');
        title(strcat('Median Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_median, '-djpeg',strcat(path_prefix,filesep,slideID,'_median_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;

        fig_mode=figure();

        y_min = 0.9*min([masked_mode_val_list(:);all_mode_val_list(:);dapi_mode_val_list(:)]);
        y_max = 1.1*max([masked_mode_val_list(:);all_mode_val_list(:);dapi_mode_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        plot(x_index,masked_mode_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_mode_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_mode_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Mode Pixel Intensity');
        title(strcat('Mode Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_mode, '-djpeg',strcat(path_prefix,filesep,slideID,'_mode_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;


        fig_std_dev=figure();

        y_min = 0.9*min([masked_std_dev_val_list(:);all_std_dev_val_list(:);dapi_std_dev_val_list(:)]);
        y_max = 1.1*max([masked_std_dev_val_list(:);all_std_dev_val_list(:);dapi_std_dev_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];

        plot(x_index,masked_std_dev_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_std_dev_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_std_dev_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Standard Deviation Pixel Intensity');
        title(strcat('Standard Deviation Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_std_dev, '-djpeg',strcat(path_prefix,filesep,slideID,'_std_dev_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;

        fig_std_err=figure();
        y_min = 0.9*min([masked_std_err_val_list(:);all_std_err_val_list(:);dapi_std_err_val_list(:)]);
        y_max = 1.1*max([masked_std_err_val_list(:);all_std_err_val_list(:);dapi_std_err_val_list(:)]);
        axes_lim=[double(x_min) double(x_max) double(y_min) double(y_max)];
        plot(x_index,masked_std_err_val_list,'-k+','LineWidth',2,'MarkerSize',5); hold on;
        plot(x_index,all_std_err_val_list,'-g+','LineWidth',2,'MarkerSize',5);
        plot(x_index,dapi_std_err_val_list,'-b+','LineWidth',2,'MarkerSize',5);
        xlabel('Number of dilations from original global mask');
        ylabel('Standard Error Pixel Intensity');
        title(strcat('Standard Error Pixel Intensity:',32,strrep(slideID,'_','-')),'FontSize',6);
        legend('Collapsed Blob Edge (Ring)', 'Collapsed Blob','DAPI Blob Edge (Ring)','Location','southoutside');
        grid on;
        axis(axes_lim);
        print(fig_std_err, '-djpeg',strcat(path_prefix,filesep,slideID,'_std_err_pixel_intensity_across_dilated_edge.jpg'), '-r400' );
        close all;
    end
    tEnd = toc(tStart);
    fprintf('Edge and Blob Intensity plot done in %d hours %d minutes and %f seconds for slides in %s \n', floor(tEnd/3600),floor(rem(tEnd,3600)/60), rem(tEnd,60),folder_path);
end
