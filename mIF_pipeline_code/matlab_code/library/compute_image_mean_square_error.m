function mean_square_error = compute_image_mean_square_error(reference_gray,move_gray)

    % Normalize images
    movingInit = mat2gray(move_gray);
    fixedInit = mat2gray(reference_gray);

    mean_square_error = immse(fixedInit,movingInit);

end