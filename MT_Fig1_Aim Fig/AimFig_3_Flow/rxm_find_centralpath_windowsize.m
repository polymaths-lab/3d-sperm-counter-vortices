function centralpath=rxm_find_centralpath_windowsize(nspiral,x0,y0,z0)

%below is for the helix AP, which removes the head wiggling
%n_points=1500;
%[x1,y1,z1,a1] = fn_inperpolate_arclength(x0,y0,z0,n_points);

%below is for the central axis AP, which extracts the main straight line of the
%swimming direction
np=length(x0);
% window (size): aim to find the central points of trajectory segments
% nspiral: the number of spirals shown in the raw trajectory
window=round(np/nspiral);%the value of 'window' changes for different cases
x2=zeros(np-window+1,1);y2=x2;z2=x2;
for i=1:np-window+1
    x2(i)=sum(x0(i:i+window-1))/window;
    y2(i)=sum(y0(i:i+window-1))/window;
    z2(i)=sum(z0(i:i+window-1))/window;
end
%define the central path/axis of (x0,y0,z0)
centralpath=[x2(1),y2(1),z2(1);x2(end),y2(end),z2(end)];
