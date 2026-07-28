function ddc_cone_bvp3_NW1_casson12_1


%--------------------------------------------------------------------------
beta=1.5;
m=2;
k=((1+m)/2);
M=0.5;
P0=0.5;
Pr=6.2;
epi=0.2;
Nr=0.8;
n=1;
Nb=0.3;
Nt=0.4;
H=0.5;
Le=2;
gamma=0.5;
Sc=2;
Pe=0.5;
om=0.3;
s=0.5;
lambda=0.5;


%--------------------------------------------------------------------------
S = 0.5;
s3 = 0.5;  %initial guess for y3(0)
 s5 = 0.5; %initial guess for y5(0)
 s7 = 0.5; %initial guess for y7(0)
 s9 = 0.5; %initial guess for y9(0)
guess = [S 1 s3 1 s5 1 s7 1 s9]; %%

options = bvpset('AbsTol',1e-5,'RelTol', 1e-5);

infinity = 2;
maxinfinity = 10;

solinit = bvpinit(linspace(0,infinity,10),guess);

%solinit = bvpinit(linspace(0,30,100),guess);
sol = bvp4c(@ddc_cone_ode,@ddc_cone_bc,solinit,options);

for Bnew = infinity+1:maxinfinity

  solinit = bvpxtend(sol,Bnew);   % Extend the solution to Bnew.
%  sol = bvp4c(@odefunc,@bcfunc,solinit,options);
 sol = bvp4c(@ddc_cone_ode,@ddc_cone_bc,solinit,options);

 x = sol.x;
y1 = sol.y(1,:);  
y2 = sol.y(2,:);
y3 = sol.y(3,:);
y4 = sol.y(4,:);
y5 = sol.y(5,:); 
y6 = sol.y(6,:); 
y7 = sol.y(7,:); 
y8 = sol.y(8,:);
y9 = sol.y(9,:);

fp=fopen('blambda2.txt','w');

mat=[x;y2;y4;y6];
fprintf('%10.6f\t%10.6f\t %10.6f\t %10.6fn',y3(1),y5(1),y7(1),y9(1));


 fprintf('%10.1f\t %10.6f\t %10.6f\t %10.6f\t %10.6f\n',Bnew,y3(1),-y5(1),-y7(1),-y9(1))

% drawnow
%f(2,1)
end
figure(1)
plot(x,y2,'b'),axis([0 10,0 1])
hold on
figure(2)
plot(x,y4,'b'),axis([0 10,0 1])
hold on
figure(3)
plot(x,y6,'b'),axis([0 10,0 1])
hold on
figure(4)
plot(x,y8,'b'),axis([0 10,0 1])
hold on



%--------------------------------------------------------------------------
function dydx = ddc_cone_ode(x,y)

dydx = [  y(2)
          y(3)
          (beta/(beta+1))*(m*y(2)^2-(k)*y(1)*y(3)-m-M*(1-y(2))-P0*(1-y(2)))
          y(5)
          (1/((1/Pr)*(1+epi*y(4))+(4/3)*Nr))*((-k)*y(1)*y(5)+((2*n+1-m)/2)*y(2)*y(4)-Nb*y(5)*y(7)-Nt*y(5)^2-H*y(4))
          y(7)
         -(k)*Le*y(1)*y(7)-(Nt/Nb)*((1/((1/Pr)*(1+epi*y(4))+(4/3)*Nr))*((-k)*y(1)*y(5)+((2*n+1-m)/2)*y(2)*y(4)-Nb*y(5)*y(7)-Nt*y(5)^2-H*y(4)))+Le*gamma*y(6)
         y(9)
          -(k)*Sc*y(1)*y(9)+Pe*y(7)*y(9)+Pe*(-(k)*Le*y(1)*y(7)-(Nt/Nb)*((1/((1/Pr)*(1+epi*y(4))+(4/3)*Nr))*((-k)*y(1)*y(5)+((2*n+1-m)/2)*y(2)*y(4)-Nb*y(5)*y(7)-Nt*y(5)^2-H*y(4)))+Le*gamma*y(6))*om+Pe*(-(k)*Le*y(1)*y(7)-(Nt/Nb)*((1/((1/Pr)*(1+epi*y(4))+(4/3)*Nr))*((-k)*y(1)*y(5)+((2*n+1-m)/2)*y(2)*y(4)-Nb*y(5)*y(7)-Nt*y(5)^2-H*y(4)))+Le*gamma*y(6))*y(8)];
end
%--------------------------------------------------------------------------
function res = ddc_cone_bc(ya,yb)
   % ya(5)-(-1/(1+epi*ya(4))) , ya(4)-1
   s=0.5; lambda=0.5;
res = [  ya(1)-s
         ya(2)-lambda
         yb(2)-1
         ya(5)-(-1/(1+epi*ya(4)))
         yb(4)
         ya(6)-1
         yb(6)
         ya(8)-1
         yb(8)];
end
%--------------------------------------------------------------------------
end