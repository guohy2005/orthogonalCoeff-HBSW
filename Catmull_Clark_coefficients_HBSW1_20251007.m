%Catmull-Clark_coefficients

clc;
clear;
CC_MAX_VALENCE= 12;
format long

pi = 3.1415;
kesi= 0.50;

% syms lamda positive real;
syms slamda real; 
u= 1.0; 
        
for theta = 0 : 15 : 90           
    C_k= cos(theta/180.0*pi)
    fid= fopen('face_lamda.txt','at');
    fprintf(fid,'\n\n\ntheta= %f, kesi= %f, C_k= %f\n',double(theta), double(kesi), double(C_k) );
    fclose(fid);
    
    for n = 3 : CC_MAX_VALENCE
        %20241002
        %基于C-B样条和渐进插值的双正交形状可控细分小波, 简写为CBSW3（HBSW1）
        %an= (3*n*slamda+(3+7*C_k)/4.0/(1.0+C_k)*(n+2+3*slamda*(1.0-n)/3.0)+3.0/4*(1.0-n))/(n+5.0);
        an= (3*n*slamda+(3+7*C_k)/4.0/(1.0+C_k)*(n+2+3*slamda*(1.0-n))/3.0+3.0/4*(1.0-slamda))/(n+5.0); % 20251003
        bn= (5.0/2+(1.0-3*slamda)*n/2.0)/n/(n+5.0);
        cn= ((7.0-n)/12.0+(n/4.0-1.0)*slamda+((n+2.0)/3.0+(1.0-n)*slamda)/(1.0+C_k))/n/(n+5.0);
          
        cc_an(n)= an;
        cc_bn(n)= bn;
        cc_cn(n)= cn;        
        cc_xn(n)=an-n*bn+n*cn;	    %对应alpha(n)
        cc_yn(n)=2.0*bn-4.0*cn;		%对应beta(n)
        cc_zn(n)=4.0*cn;			%对应gama(n)   
    end
    
    % firstly,calculate the lamda
     for n0= 3 : CC_MAX_VALENCE
        for n1= 3 : CC_MAX_VALENCE
                CC_Omega_edge(n0,n1,slamda,u,cc_an,cc_bn,cc_cn,cc_xn,cc_yn,cc_zn,CC_MAX_VALENCE,C_k); %wavelets for edge-points
        end    
     end   
end

