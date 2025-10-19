clear
clc
coofficients1=load('coefficients1.mat');
coofficients1=coofficients1.coefficients;
lo=coofficients1;
M=89;
GM = 3986004.418*10^8;
R = 0.63781363E+07;
theta1=zeros(M+1,M+1);
lan1=zeros(M+1,M+1);
i=1;
for p=0:M
    lan1(:,p+1)=(2*pi*p)/(M+1);
    theta1(i,:)=(pi*p)/(M+1);
    i=i+1;
end
theta=theta1(:,1);
lan=lan1(1,:);
lan=lan';
X=R*sin(theta1).*cos(lan1);
Y=R*sin(theta1).*sin(lan1);
Z=R*cos(theta1);
r=sqrt(X.^2+Y.^2+Z.^2);
X1=reshape(X,(M+1)*(M+1),1);
Y1=reshape(Y,(M+1)*(M+1),1);
Z1=reshape(Z,(M+1)*(M+1),1);
Norm=sqrt((X1.^2)+(Y1.^2)+(Z1.^2));
xx=Norm;
yy=Norm;
[P,nw]= potansiel(M ,GM,R,r,lo,theta,lan );
A=zeros((M+1)*(M+1),(M+1)*(M+1));
h=0.89;
for i=1:(M+1)*(M+1);
ker=(((X1(i)^2)*(Y1.^2))-((h^2)*(R^4)))./((((X1(i)^2)*(Y1.^2)+((h^2)*(R^4))-2*h*(R^2)*dot(repmat(X1(i),(M+1)*(M+1),1),Y1)).^(3/2))*4*pi);
p=nw;
A(i,:)=ker;
end
t=p;
t=t+randn(8100,1);
% [U,s,V]=csvd(A);
load U
load s
load V
k_l=l_curve(U,s,A'*t,'tsvd');
x_tsvd_l=tsvd(U,s,V,A'*t,k_l);
alpha=inv(A+k_l*eye((M+1)*(M+1),(M+1)*(M+1)))*t;
lambda_gcv=gcv(U,s,t);
x=inv(A+lambda_gcv*eye((M+1)*(M+1),(M+1)*(M+1)))*t;
e=nw-(A+lambda_gcv*eye((M+1)*(M+1),(M+1)*(M+1)))*x;
cv=reshape(e,[90,90]);
figure;
% surf(Res1)
surf(cv)
colorbar;
colormap('jet')
SN=10*log10(sum((nw)./(e)));
load SNR
figure;
plot(SNR(1,:),SNR(2,:),'ks-','color','b','markerfacecolor','k')
xlabel('h')
ylabel('SNR normaliz')
title('h=0.89')
Phi1=90-rad2deg(theta1);
Lamda1=rad2deg(lan1);
[meshgridLam,meshgridPhi]=meshgrid(min(Lamda1(1,:)):(max(Lamda1(1,:))-min(Lamda1(1,:)))/512:max(Lamda1(1,:)),max(Phi1(:,1)):-(max(Phi1(:,1))-min(Phi1(:,1)))/512:min(Phi1(:,1)),2);
figure;
title(' "e" at n=360 ');
ax=worldmap('World');
setm(ax,'Origin',[0 180 0]);
land=shaperead('landareas', 'UseGeoCoords', true);
geoshow(ax,land,'FaceColor',[0.5 0.7 0.5]);
F2=reshape(e,M+1,M+1);

values=F2';
z1=griddata(Phi1,Lamda1,values,meshgridPhi,meshgridLam);
surfm(meshgridPhi,meshgridLam,z1);
colormap('jet');
colorbar('SouthOutside')