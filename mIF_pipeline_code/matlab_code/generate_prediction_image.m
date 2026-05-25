%Function to generate prediction images for visualization

%INPUT
%OUTPUT


% All rights reserved, Malay Singh, A*STAR, IMCB-CMPL 2020

function prediction_color_image= generate_prediction_image (prediction_binary_mask_resized,prediction_name_list,tissue_mask)

    no_prediction_region_color = 0; %255,0
    prediction_color_image_red = no_prediction_region_color*ones(size(prediction_binary_mask_resized{1}));
    prediction_color_image_green = no_prediction_region_color*ones(size(prediction_binary_mask_resized{1}));
    prediction_color_image_blue = no_prediction_region_color*ones(size(prediction_binary_mask_resized{1}));
    
    for prediction_index =1: length(prediction_name_list)
        %         fprintf('Checking: %s\n',prediction_name_list{prediction_index});
        switch lower(extractAfter(prediction_name_list{prediction_index},'Prediction_'))
  
            
% 
%     if final_decision_class(i)==3 %%green for G3
%          [r(i),g(i),b(i)] = hsv2rgb([0.3 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==4 %%yellow for G4
%          [r(i),g(i),b(i)] = hsv2rgb([0.15 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==5 %%red for G5
%          [r(i),g(i),b(i)] = hsv2rgb([1 final_decision_score(i) 1]); 
%      elseif final_decision_class(i)==2 %% blue for Normal
%          [r(i),g(i),b(i)] = hsv2rgb([0.7 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==1 %% cyan for Stroma
%          [r(i),g(i),b(i)] = hsv2rgb([0.5 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==6 %%unknown for unkown
%          [r(i),g(i),b(i)] = deal(0.7);

            case {"he_g3"}                
                color = hsv2rgb([0.3 1 1]);
                
            case {"he_g4"}
                color = hsv2rgb([0.15 1 1]);                
                
            case {"he_g5"}
                color = hsv2rgb([1 1 1]);
                
            case {"he_normal"}
                color = hsv2rgb([0.7 1 1]);
                
            case {"he_stroma"}
                color = hsv2rgb([0.5 1 1]);
                
            case {"he_unkown"}
                color =  [0.7, 0.7, 0.7];
            
            otherwise
                color =[1,1,1];
        end
        color = 255*color;
        
        index = prediction_binary_mask_resized{prediction_index}>0;
        prediction_color_image_red(index)=color(1);
        prediction_color_image_green(index)=color(2);
        prediction_color_image_blue(index)=color(3);
    end

    prediction_color_image_red(~tissue_mask)=no_prediction_region_color;
    prediction_color_image_blue(~tissue_mask)=no_prediction_region_color;
    prediction_color_image_green(~tissue_mask)=no_prediction_region_color;


    % Recombine the individual color channels to create the original RGB image again.
    prediction_color_image = cat(3, uint8(prediction_color_image_red), uint8(prediction_color_image_green), uint8(prediction_color_image_blue));
    %
    % figure();  imshow(annotation_color_image); title('Colored annotation image');
    % %
    % %     figure();  imshow(white_mask); title('No annotation');
    %
    % fprintf('Done\n');

end
%      %             Index 1 – Stroma
            %             Index 2 – Normal
            %             Index 3,4,5 – G3, G4, G5
            %             Index 6 – Unknown
            %             Index 0 - Background
% 
% 
%     if final_decision_class(i)==3 %%green for G3
%          [r(i),g(i),b(i)] = hsv2rgb([0.3 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==4 %%yellow for G4
%          [r(i),g(i),b(i)] = hsv2rgb([0.15 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==5 %%red for G5
%          [r(i),g(i),b(i)] = hsv2rgb([1 final_decision_score(i) 1]); 
%      elseif final_decision_class(i)==2 %% blue for Normal
%          [r(i),g(i),b(i)] = hsv2rgb([0.7 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==1 %% cyan for Stroma
%          [r(i),g(i),b(i)] = hsv2rgb([0.5 final_decision_score(i) 1]);
%      elseif final_decision_class(i)==6 %%unknown for unkown
%          [r(i),g(i),b(i)] = deal(0.7);
%      end
