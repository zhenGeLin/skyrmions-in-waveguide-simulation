% Change the length of colormap
    function mycolormap = custommap(oldcm,newlength)
        oldlength = length(oldcm);
        cindex = linspace(1,oldlength,newlength);
        r = interp1([1:oldlength],oldcm(:,1),cindex);
        g = interp1([1:oldlength],oldcm(:,2),cindex);
        b = interp1([1:oldlength],oldcm(:,3),cindex);
        mycolormap = [r' g' b'];
    end