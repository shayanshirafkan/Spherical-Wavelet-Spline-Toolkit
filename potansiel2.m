function [F] = potansiel2(M ,J,GM,R,r,coef,theta,lan )
anm=zeros(M,M);
bnm=zeros(M,M);
k=1;
for j=2:2^(J+2)-1
anm(j+1,1:j+1)=coef(k:k+j,3);
bnm(j+1,1:j+1)=coef(k:k+j,4);
k=k+j+1;
end
Pnm=zeros(2^(J+2),max(size(theta)));
m=zeros(1,2^(J+2));
LAM=repmat(lan,1,2^(J+2));
matt2=zeros(max(size(lan)),max(size(theta)));
r=R;

for i=2:2^(J+2)-1
Pnm(1:i+1,:)=legendre(i,cos(theta),'norm');
Pnm(1,:)=sqrt(2).*Pnm(1,:);
Pnm(2:i+1,:)=2.*Pnm(2:i+1,:);
m(1,1:i+1)=0:i;
m=repmat(m,max(size(lan)),1);
C_nm=repmat(anm(i+1,:),max(size(lan)),1);
S_nm=repmat(bnm(i+1,:),max(size(lan)),1);
Sigma=(((C_nm.*cos(m.*LAM)+S_nm.*sin(m.*LAM)))*Pnm)';
matt=(((R./(r)).^(i)).*Sigma)';
matt2=matt2+matt;
Pnm=zeros(2^(J+2),max(size(theta)));
m=zeros(1,2^(J+2));
end
Sigma=[];
F=(GM./r)+((GM./r).*matt2);
F=F(:); F=F';
end
