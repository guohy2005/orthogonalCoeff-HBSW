%Catmull-Clark_coefficients

function [mylamda,mykesi]=CC_Omega_face(n0,n1,n2,n3,a_edge,slamda,cc_an,cc_bn,cc_cn, ...
                                 cc_xn,cc_yn,cc_zn,norm_coef_edge,order_edge,C_k)
n(1)=n0;n(2)=n1;n(3)=n2;n(4)=n3,
b=cc_bn(4);
c=cc_cn(4);

order_face= 4;
a= zeros(order_face,order_face+1);
a= sym('a',[1,order_face]);


norm_coef_face= 1.0 + 1.0/(1+C_k)^2 ...
                + (cc_zn(n0)^2+cc_zn(n1)^2+cc_zn(n2)^2+cc_zn(n3)^2);            
            
for i = 1 : order_face
    a(i,i)=   n(i)/32.0/(1.0+C_k)^2 ...
            + n(i)*((C_k+1.0/2)/2.0/(1.0+C_k))^2 ...
            + n(i)*(1.0/16) ...
            + cc_an(n(i))^2 + cc_bn(n(mymod(i+1,4)))^2 ...
            + cc_cn(n(mymod(i+2,4)))^2 + cc_bn(n(mymod(i+3,4)))^2 ...
            + (n(i)-2)*b^2 ...
            + (n(i)-1)*c^2;        
    simplify(a(i,i)); 
        
    a(i,order_face+1)= (1.0/4) ...
                + (3+4*C_k)/8.0/(1.0+C_k)^2 ...
                + cc_an(n(i))*cc_zn(n(i)) ...
                + cc_bn(n(mymod(i+1,4)))*cc_zn(n(mymod(i+1,4))) ...
                + cc_cn(n(mymod(i+2,4)))*cc_zn(n(mymod(i+2,4))) ...
                + cc_bn(n(mymod(i+3,4)))*cc_zn(n(mymod(i+3,4)));
    simplify(a(i,order_face+1)); 
                 
    coef= (1.0/8) ...
            + ((C_k+1.0/2)^2+C_k+5.0/8)/4.0/(C_k+1.0)^2 ...
            + cc_an(n(i))*cc_bn(n(i)) ...
            + cc_an(n(mymod(i+1,4)))*cc_bn(n(mymod(i+1,4))) ...
            + cc_bn(n(mymod(i+2,4)))*cc_cn(n(mymod(i+2,4))) ...
            + cc_bn(n(mymod(i+3,4)))*cc_cn(n(mymod(i+3,4))) ...
            + 2.0*b*c;        
    simplify(coef); 
        
    if i<order_face
        a(i,i+1)= coef;
    else
        a(1,4)= coef;
    end
end

for i= 1 : order_face
    if n(i)==(order_face-1)
         add(i)= 1;
    else
         add(i)= 0;
    end    
end

for i= 1 : 2
    coef=  1.0/16 ...
            + (C_k+1.0/2)/4.0/(1.0+C_k)^2 ...
            + cc_an(n(i))*cc_cn(n(i)) ...
            + cc_an(n(mymod(i+2,4)))*cc_cn(n(mymod(i+2,4))) ...
            + cc_bn(n(mymod(i+1,4)))^2 ...
            + cc_bn(n(mymod(i+3,4)))^2 ...
            + (add(mymod(i+1,4))+ add(mymod(i+3,4)))*((1.0/16)^2+c^2);        
        
    simplify(coef); 
        
    a(i,i+2)= coef;
end

for i= 2 : order_face
    for j= 1 : i-1
        a(i,j)= a(j,i);
    end
end


[fu,fv]=size(a)
for i= 1 : fu
    column(i)= a(i,fv);
    a(i,fv)= a(i,fv)*(-1.0);
end

[x]=Gauss(a);

eu=0;
for  i = eu+1 : fu
    omega(i)= x(i);
    collect(omega(i));
    norm_coef_face= norm_coef_face+ omega(i)*column(i);
end
ruo= 1.0;
norm_coef_face= collect(1.0-norm_coef_face*ruo);

disp(['求解方程,计算精确解lamda,kesi'])
[mylamda]=solve(norm_coef_face,'slamda')
end


function [k]= mymod(n,m)
    if n==m
        k= n;
    else
        k= mod(n,m);
    end
end

function [x]=Gauss(A)
    [m,n]= size(A);
    for i=1 : (m-1)
        for j= i+1 : m
            A(j,:)= A(j,:)-A(i,:)*A(j,i)/A(i,i);
        end
        A;
    end

    x(m)=A(m,n)/A(m,m);
    for i= m-1: -1:1
        x(i)= (A(i,n)-A(i,i+1:m)*x(i+1:m)')/A(i,i);
    end
end
