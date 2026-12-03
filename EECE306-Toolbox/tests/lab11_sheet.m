function s = lab11_sheet(h,I,nPhi,nZ)
% Unit-radius solenoid with 20 turns spread uniformly over height h.
s = em.src.surfCurrent(@(r) (20*I/h)*[-r(:,2),r(:,1),0*r(:,1)], ...
    @(u,v)[cos(u),sin(u),v],[0 2*pi],[-h/2 h/2],nPhi,nZ);
end
