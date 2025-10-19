function [ P,nw ] = potansiel(M ,GM,R,r,coef,theta,lan )
anm=zeros(M+1,M+1);
bnm=zeros(M+1,M+1);
k=1;
for j=2:M
anm(j+1,1:j+1)=coef(k:k+j,3);
bnm(j+1,1:j+1)=coef(k:k+j,4);
k=k+j+1;
end
Pnm=zeros(M+1,max(size(theta)));
t=zeros(1,M+1);
LAM=repmat(lan,1,M+1);
matt2=zeros(max(size(lan)),max(size(theta)));
for i=2:M
Pnm(1:i+1,:)=legendre(i,cos(theta),'norm');
Pnm(1,:)=sqrt(2).*Pnm(1,:);
Pnm(2:i+1,:)=2.*Pnm(2:i+1,:);
t(1,1:i+1)=0:i;
t=repmat(t,max(size(lan)),1);
C_nm=repmat(anm(i+1,:),max(size(lan)),1);
S_nm=repmat(bnm(i+1,:),max(size(lan)),1);
Sigma=(((C_nm.*cos(t.*LAM)+S_nm.*sin(t.*LAM)))*Pnm)';
matt=(((R./(r)).^(i)).*Sigma)';
matt2=matt2+matt;
Pnm=zeros(M+1,max(size(theta)));
t=zeros(1,M+1);
end
Sigma=[];
F=(GM./r)+((GM./r).*matt2);
nw=reshape(F,(M+1)*(M+1),1);
P=nw.*100;
end

