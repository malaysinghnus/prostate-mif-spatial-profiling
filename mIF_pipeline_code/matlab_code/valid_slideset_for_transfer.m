%Function to check if the given slide set is valid to be transferred
%OUTPUT
% if the file is to be copied. we check if the file was copied before and
% it is upto 100 sets

% All rights reserved, Malay Singh, A*STAR, CVPD, BII, 2023
function  status = valid_slideset_for_transfer(slideID,past_copy_table, valid_count)
    
    slideID_list= past_copy_table.slide_ID;
    temp = ismember(slideID_list, slideID);
    status = ~sum(temp) >0;
    if valid_count >99
        status =false;
    end
end
