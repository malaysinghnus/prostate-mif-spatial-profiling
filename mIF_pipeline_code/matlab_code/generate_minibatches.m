function sample_list = generate_minibatches(batch_id,valid_list_PDL1,valid_list_PD1,valid_list_Tact,num_images )

    %Sample batches of num_images in each kit
    s = RandStream('mlfg6331_64');
    valid_list_PDL1=valid_list_PDL1(randperm(s,length(valid_list_PDL1)));
    s = RandStream('mlfg6331_64');
    valid_list_PD1=valid_list_PD1(randperm(s,length(valid_list_PD1)));
    s = RandStream('mlfg6331_64');
    valid_list_Tact=valid_list_Tact(randperm(s,length(valid_list_Tact)));
    
    
    l_index = 1;
    num_mini_batch_PDL1 = int64( floor(length(valid_list_PDL1)/num_images));
    num_mini_batch_PD1 = int64( floor(length(valid_list_PD1)/num_images));

    num_images_tact = num_images;
    if batch_id ==1
        num_images_tact = num_images-1;
        num_mini_batch_Tact = int64( floor(length(valid_list_Tact)/num_images_tact)) -1;
    else
        num_mini_batch_Tact = int64( floor(length(valid_list_Tact)/num_images_tact));
    end



    
    selected_list = [];
    for batch_index = 1:num_mini_batch_PDL1
        sample_list{l_index} = valid_list_PDL1([1+(batch_index-1)*num_images:(batch_index)*num_images]);
        selected_list = [valid_list_PDL1([1+(batch_index-1)*num_images:(batch_index)*num_images]), selected_list];
        l_index = l_index+1;
    end
    temp_list = setdiff(valid_list_PDL1,selected_list);

    if(~isempty(temp_list))
        sample_list{l_index} = temp_list;
        l_index = l_index+1;
    end
    
    selected_list = [];
    for batch_index = 1:num_mini_batch_PD1
        sample_list{l_index} = valid_list_PD1([1+(batch_index-1)*num_images:(batch_index)*num_images]);
        selected_list = [valid_list_PD1([1+(batch_index-1)*num_images:(batch_index)*num_images]), selected_list];
        l_index = l_index+1;
    end

    temp_list = setdiff(valid_list_PD1,selected_list);

    if(~isempty(temp_list))
        sample_list{l_index} = temp_list;
        l_index = l_index+1;
    end

    selected_list = [];
    for batch_index = 1:num_mini_batch_Tact
        sample_list{l_index} = valid_list_Tact([1+(batch_index-1)*num_images_tact:(batch_index)*num_images_tact]);
        selected_list = [valid_list_Tact([1+(batch_index-1)*num_images_tact:(batch_index)*num_images_tact]), selected_list];
        l_index = l_index+1;
    end

    temp_list = setdiff(valid_list_Tact,selected_list);
   
    if(~isempty(temp_list))
        sample_list{l_index} = temp_list;
        l_index = l_index+1;
    end

    fprintf('minibatch id- >num_images\n');
    for sample_index = 1:length(sample_list)
        index_list = sample_list{sample_index};
        fprintf('%d- >%d\n',sample_index, length(index_list))
    end
    fprintf('minibatch generated.\n');

    close all;
end


% 
% for sample_index = 1:length(sample_list)
%     index_list = sample_list{sample_index};
%     fprintf('%d- >%d\n',sample_index, length(index_list))
% end
