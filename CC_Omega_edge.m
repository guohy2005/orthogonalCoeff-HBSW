%Catmull-Clark_coefficients

function CC_Omega_edge(n0,n1,slamda,u,cc_an,cc_bn,cc_cn,cc_xn,cc_yn,cc_zn,CC_MAX_VALENCE,C_k)
    n(1)=n0;
    n(2)=n1

    b=cc_bn(4);
    c=cc_cn(4);
    gama= cc_zn(4);

    d(1)= (0.5+C_k)/(2.0*(1+C_k));
    d(2)= (0.5+C_k)/(2.0*(1+C_k));
    e(1)= 1.0/(8.0*(1+C_k));
    e(2)= 1.0/(8.0*(1+C_k));
    f(1)= 1.0*u/4;
    f(2)= 1.0*u/4;
    yuz(1)= cc_yn(n0)+ u*cc_zn(n0)/2.0;
    yuz(2)= cc_yn(n1)+ u*cc_zn(n1)/2.0;

    order_edge= 6;

    norm_coef_edge= u*u/8.0  ...
                   + ((C_k+u/4.0)^2+3.0/32*u*u)/((1.0+C_k)^2)
                   + u*u/4.0*gama*gama ...
                   + yuz(1)^2 + yuz(2)^2;

    for i = 1 : 2
        a(i,order_edge+1)= (C_k+u/4.0)*(C_k+1.0/2)/2.0/(1.0+C_k)^2 ...
                 + u/8.0/(1.0+C_k) + u/8.0 ...
                 + u*gama*(b+c)/2.0 ...
                 + cc_an(n(i))*yuz(i) +cc_bn(n(3-i))*yuz(3-i);
        simplify(a(i,order_edge+1));

        a(2+i,order_edge+1)= u/16.0 + gama*(b + cc_an(4))*u/4.0 ...
                  + ((1.0+u)*C_k+7.0/8*u)/8.0/(1.0+C_k)^2 ...
                  + cc_cn(n(i))*yuz(i)+ cc_bn(n(3-i))*yuz(3-i)
        simplify(a(2+i,order_edge+1));

        a(7-i,order_edge+1)= a(2+i,order_edge+1);

        a(i,i)= (((C_k+1.0/2)^2 + 1.0/8)/4.0/(1.0+C_k)^2 + 1.0/16)*n(i) ...
                   + cc_an(n(i))^2+ cc_bn(n(3-i))^2 ...
                   + (n(i)-1)*b^2+ n(i)*c^2;
        simplify(a(i,i));

        a(2+i,2+i)= (8*(C_k+1.0/2)^2+1.0)/8.0/(1.0 + C_k)^2 + 1.0/4 ...
              + cc_an(4)^2+ cc_cn(n(i))^2+ cc_bn(n(3-i))^2 ...
              + 3*(b^2+ c^2);
        simplify(a(2+i,2+i));

        a(7-i,7-i)= a(2+i,2+i);

        a(i,5-i)= ((C_k+1.0/2)^2 + C_k + 5.0/8)/4.0/(1.0+C_k)^2 + 1.0/8 ...
                + cc_an(n(i))*cc_bn(n(i)) ...
                + cc_bn(n(3-i))*cc_cn(n(3-i)) ...
                + cc_an(4)*b ...
                + 3*b*c;
        simplify(a(i,5-i));

        a(i,4+i)= a(i,5-i);
    end

    i=1;
    a(i,i+1)= ((C_k+1.0/2)^2 + C_k + 5.0/8)/4.0/(1.0+C_k)^2 + 1.0/8 ...
                + cc_an(n(i))*cc_bn(n(i)) ...
                + cc_an(n(3-i))*cc_bn(n(3-i)) ...
                + 4*b*c;
    simplify(a(i,i+1));

    a(i+2,i+3)= ((C_k+1.0/2)^2 + C_k + 5.0/8)/4.0/(1.0+C_k)^2 + 1.0/8 ...
                + cc_bn(n(i))*cc_cn(n(i)) ...
                + cc_bn(n(3-i))*cc_cn(n(3-i)) ...
                + 2*b*c+ 2*cc_an(4)*b;          
    simplify(a(i+2,i+3));

    a(i+4,i+5)= a(i+2,i+3);

    for i= 1 : 2
        if n(i)==3
             add(i)= 1;
        else
             add(i)= 0;
        end    
    end

    for i= 1 : 2 
        coef= cc_bn(n(i))^2+ cc_cn(n(3-i))^2;
        if (n(i)==4)
            coef= coef+ c^2+ 2*e(i)^2;
        else if (n(i)>4)
                coef= coef+ e(i)^2;
            else 
                coef= coef+ 4*e(i)*d(i)+ f(i)^2 ...
                        + b^2+ 2*cc_an(4)*c+ e(i)^2;
            end
        end
        a(5-i,4+i)= coef;
        simplify(a(5-i,4+i));
    end

    i=1;
    a(3,5)= cc_bn(n(i))*cc_cn(n(i)) ...
          + cc_bn(n(3-i))*cc_cn(n(3-i)) ...
          + e(i)^2 + (add(1)+add(2))*(e(i)^2+ b*c);
    simplify(a(3,5));

    a(4,6)= a(3,5);

    pair=[1 3; 1 6; 2 4; 2 5];
    for k= 1: 4
        i= pair(k,1);
        j= pair(k,2);
        a(i,j)=  4*e(i)*d(i)+ f(i)^2 ...
                + cc_an(n(i))*cc_cn(n(i)) ...
                + cc_an(4)*c ...
                + cc_bn(n(3-i))^2 + b^2 ...
                + add(3-i)*(e(i)^2+ c^2);       
        simplify(a(i,j));          
    end

    for i= 2 : order_edge
        for j= 1 : i-1
            a(i,j)= a(j,i);
        end
    end

    a_edge= a;

     pair=[
         3,3,3,3; 
         3,3,3,4;
         3,3,3,5;
         3,3,4,4;
         3,3,4,6;
         3,3,5,3;
         3,3,5,4; 
         3,3,5,5;
         3,3,6,4;
         3,4,3,4;
         3,4,3,5;
         3,4,4,3;
         3,4,4,4; 
         3,4,4,5;
         3,4,4,6;
         3,4,5,4;
         3,4,5,5;
         3,4,5,6;
         3,5,3,4;
         3,5,3,5;
         3,5,4,3;
         3,5,4,4;
         3,5,5,3;
         3,6,4,4;
         4,3,3,3;
         4,3,3,4;
         4,3,3,5;
         4,3,4,3;
         4,3,4,4;
         4,3,4,5;
         4,3,4,6;
         4,3,4,7;
         4,3,5,3;
         4,3,5,4;
         4,3,5,5;
         4,3,5,6;
         4,3,7,4;
         4,4,3,3;
         4,4,3,4;
         4,4,3,5;
         4,4,4,3;
         4,4,4,4;
         4,4,4,5;
         4,4,4,6;
         4,4,4,7;
         4,4,5,3;
         4,4,5,4;
         4,4,5,5;
         4,4,6,3;
         4,4,6,4;
         4,4,7,4;
         4,5,3,3;
         4,5,3,4;
         4,5,3,5;
         4,5,3,6;
         4,5,4,3;
         4,5,4,4;
         4,5,4,5;
         4,5,5,3;
         4,5,5,4;
         4,5,5,5;
         4,5,6,4;
         4,6,3,3;
         4,6,4,3;
         4,6,4,4;
         4,6,4,5;
         4,6,5,4;
         4,7,3,3;
         4,7,4,4;
         5,3,3,3;
         5,3,3,4;
         5,3,3,5;
         5,3,4,3;
         5,3,4,4;
         5,3,4,5;
         5,3,4,6;
         5,3,5,3;
         5,3,5,4;
         5,3,5,5;
         5,3,6,3;
         5,3,6,4;
         5,3,7,3;
         5,4,3,3;
         5,4,3,4;
         5,4,3,5;
         5,4,4,3;
         5,4,4,4;
         5,4,4,5;
         5,4,4,6;
         5,4,5,3;
         5,4,5,4;
         5,4,5,5;
         5,4,5,6;
         5,4,6,4;
         5,5,3,3;
         5,5,3,4;
         5,5,3,5;
         5,5,4,3;
         5,5,4,4;
         5,5,4,5;
         5,5,5,3;
         5,5,5,4;
         5,5,5,5;
         5,6,4,4;
         6,3,4,3;
         6,3,4,4;
         6,3,5,4;
         6,4,3,4;
         6,4,3,5;
         6,4,4,3;
         6,4,4,4;
         6,4,5,3;
         6,4,5,4;
         6,4,6,4;
         6,4,6,5;
         6,5,4,4;
         6,5,5,3;
         7,3,4,4;
         7,3,7,4;
         7,4,3,3;
         7,4,4,4;
         8,4,4,4;
         9,4,4,4;
         10,4,4,4;
         11,4,4,4;
         12,4,4,4    
      ]; % 126


     for n2= 3 :  CC_MAX_VALENCE
          for n3= 3 :  CC_MAX_VALENCE    
            % select the data
            for i=1 : 126
                pn0= pair(i,1);
                pn1= pair(i,2);
                pn2= pair(i,3);
                pn3= pair(i,4);   

                if (n0==pn0 && n1==pn1 && n2==pn2 && n3==pn3)
    %                  wavelets for face-points   
                     [mylamda]= CC_Omega_face(n0,n1,n2,n3,a_edge,slamda,cc_an,cc_bn,cc_cn,cc_xn,cc_yn,cc_zn,norm_coef_edge,order_edge,C_k);  
    %                  write the lamda into txt file.
                     save_lamda(n0,n1,n2,n3,mylamda); 
                end
            end            
          end
     end             
             
end

