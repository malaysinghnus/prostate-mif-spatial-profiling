clear; close all; clc;
prediction_name_list{1} = 'HE_G3';
prediction_name_list{2} = 'HE_G4';
prediction_name_list{3} = 'HE_G5';
prediction_name_list{4} = 'HE_Normal';
prediction_name_list{5} = 'HE_Stroma';
prediction_name_list{6} = 'HE_Unknown';


fig = figure(1);
for prediction_index = 1:length(prediction_name_list)-1 %We don't parse Unknown region
    
    prediction_name = prediction_name_list{prediction_index};
    switch lower(prediction_name)
        case {"he_g3"}
            color = hsv2rgb([0.3 1 1]);
            colorbar_tick_labels_updated{prediction_index} = 'Gleason Grade 3';
        case {"he_g4"}
            color = hsv2rgb([0.15 1 1]);
            colorbar_tick_labels_updated{prediction_index} = 'Gleason Grade 4';
        case {"he_g5"}
            color = hsv2rgb([1 1 1]);
            colorbar_tick_labels_updated{prediction_index} = 'Gleason Grade 5';
        case {"he_normal"}
            color = hsv2rgb([0.7 1 1]);
            colorbar_tick_labels_updated{prediction_index} = 'Normal';
        case {"he_stroma"}
            color = hsv2rgb([0.5 1 1]);
            colorbar_tick_labels_updated{prediction_index} = 'Stroma';
        case {"he_unkown"}
            color =  [0.7, 0.7, 0.7];
            colorbar_tick_labels_updated{prediction_index} = 'Unknown';
        otherwise
            color =[1,1,1];
    end
    color_map_updated(prediction_index,:) = color;
    
    plot(NaN,NaN,'s','Color',color,'MarkerFaceColor',color,'LineWidth',3,'MarkerSize',30); hold on;
    fprintf('%s:--> %1.2f %1.2f %1.2f\n',prediction_name,color(1),color(2),color(3));
end
legend(colorbar_tick_labels_updated);
set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
close all;
clear colorbar_tick_labels_updated

kit_name = 'pd-l1';
phenotype_name = get_phenotype_name(kit_name);
spatial_phenotype_count =6;
spatial_phenotype_index_list=[16:19,23,25];
[newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],spatial_phenotype_count-4);
ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan

fig = figure(1);
colorbar_tick_labels_updated{1} = 'Non Ultivue';
color = [0 0 0];
plot(NaN,NaN,'o','Color',color,'MarkerFaceColor',color,'LineWidth',3,'MarkerSize',20); hold on;
for phen_iter =1:spatial_phenotype_count
    color = ultivue_color_map(phen_iter+1,:);
    plot(NaN,NaN,'o','Color',color,'MarkerFaceColor',color,'LineWidth',3,'MarkerSize',20); hold on;
    full_phenotype_name = get_full_phenotype_name( phenotype_name{spatial_phenotype_index_list(phen_iter)},kit_name);
    fprintf('%s:--> %1.2f %1.2f %1.2f\n',full_phenotype_name,color(1),color(2),color(3));
    colorbar_tick_labels_updated{phen_iter+1} = strrep(full_phenotype_name,'_',' ');
end

legend(colorbar_tick_labels_updated);
set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
close all;



clear colorbar_tick_labels_updated

kit_name = 'pd-1';
phenotype_name = get_phenotype_name(kit_name);
spatial_phenotype_count =8;
spatial_phenotype_index_list = [16:21,23,26];
[newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],spatial_phenotype_count-4);
ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan

fig = figure(1);
colorbar_tick_labels_updated{1} = 'Non Ultivue';
color = [0 0 0];
plot(NaN,NaN,'o','Color',color,'MarkerFaceColor',color,'LineWidth',3,'MarkerSize',20); hold on;
for phen_iter =1:spatial_phenotype_count
    color = ultivue_color_map(phen_iter+1,:);
    plot(NaN,NaN,'o','Color',color,'MarkerFaceColor',color,'LineWidth',3,'MarkerSize',20); hold on;
    full_phenotype_name = get_full_phenotype_name( phenotype_name{spatial_phenotype_index_list(phen_iter)},kit_name);
    fprintf('%s:--> %1.2f %1.2f %1.2f\n',full_phenotype_name,color(1),color(2),color(3));
    colorbar_tick_labels_updated{phen_iter+1} = strrep(full_phenotype_name,'_',' ');
end

legend(colorbar_tick_labels_updated);
set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
close all;


clear colorbar_tick_labels_updated

kit_name = 't-act';
phenotype_name = get_phenotype_name(kit_name);
spatial_phenotype_count =9;
spatial_phenotype_index_list = [16:23,26];
[newDefaultColors_gradient,~]=colorGradient([1 0 1 ],[0 0.5 0.5],spatial_phenotype_count-4);
ultivue_color_map = [0 0 0 ; 0 1 0 ; 1 1 0 ;1 0 0 ; 0 1 1 ;newDefaultColors_gradient];  % Black, Green, Yellow, Red, Cyan, Magenta to Faint Cyan

fig = figure(1);
colorbar_tick_labels_updated{1} = 'Non Ultivue';
color = [0 0 0];
plot(NaN,NaN,'o','Color',color,'MarkerFaceColor',color,'LineWidth',3,'MarkerSize',20); hold on;
for phen_iter =1:spatial_phenotype_count
    color = ultivue_color_map(phen_iter+1,:);
    plot(NaN,NaN,'o','Color',color,'MarkerFaceColor',color,'LineWidth',3,'MarkerSize',20); hold on;
    full_phenotype_name = get_full_phenotype_name( phenotype_name{spatial_phenotype_index_list(phen_iter)},kit_name);
    fprintf('%s:--> %1.2f %1.2f %1.2f\n',full_phenotype_name,color(1),color(2),color(3));
    colorbar_tick_labels_updated{phen_iter+1} = strrep(full_phenotype_name,'_',' ');
end

legend(colorbar_tick_labels_updated);
set(gcf, 'units','normalized','outerposition',[0 0 1 1]); % Maximize figure.
close all;

