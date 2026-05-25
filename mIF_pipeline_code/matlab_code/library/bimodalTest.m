function b =  bimodalTest( y)
    len=length(y);
    b = false;
    modes = 0;

    for k=2:len-1
        if (y(k-1) < y(k) && y(k+1) < y(k)) 
            modes= modes+1;
            if (modes>2)
                b= false;
                return;
            end
        end
    end
    if (modes == 2)
        b = true;
    end

end
