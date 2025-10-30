%write the lamda into txt file.

function save_lamda(n0,n1,n2,n3,mylamda,theta,kesi)
    [u,v]=size(mylamda);
    maxval= -99999.0;
    fid= fopen('face_lamda.txt','at');
    count= 0;


    for i= 1:u
        curval= mylamda(i,1);
        if  isreal(curval)

            if count==0
                fprintf(fid,'\n(%d,%d,%d,%d)=%f',int16(n0),int16(n1),int16(n2),int16(n3),double(curval));
            else
                fprintf(fid,'\t%f',double(curval));
            end
            count=count+1;
        end
    end
    count= 0;

    fclose(fid);
end
