!*******************************************************************************
! agrid3d.f90  --  prototype: 3D elastic wave propagation on unstructured
!                  tetrahedral meshes (3D extension of agrid, F. Bethmann)
!
! Scheme (velocity-stress, staggered in space and time, like agrid):
!   - velocities vx,vy,vz at the mesh nodes
!   - stresses sxx,syy,szz,syz,sxz,sxy constant inside each tetrahedron
!   - stress rate in a tet from the gradient of the linear (P1) velocity field
!       (3D version of agrid's pder12; Zhang & Liu 2002 eq. 10)
!   - node acceleration from the integral equilibrium of the stresses around
!     the node with lumped mass M_a = sum(rho*V/4)
!       (3D version of agrid's pder21; Zhang & Liu 2002 eq. 9)
!   - free surface: natural (no traction term), exactly as in agrid
!   - leapfrog in time; dt from the largest eigenvalue of M^-1 K (power
!     iteration), so any mesh gives a stable time step
!   - absorbing zones: Cerjan taper on sides and bottom
!
! Mesh: TetGen format (<base>.node, <base>.ele), node indices 0- or 1-based,
!       optional element attribute = region number (materials per region).
! Coordinates: x, y horizontal, z UP.
!
! Input: namelist file (default agrid3d.par, or first command-line argument)
! Output: <outname>_seis.txt   t, then vx vy vz for every receiver
!         <outname>_rec.txt    receiver -> node coordinates
!         <outname>_surf_xyz.f32, <outname>_surf_vz.f32  (snapshots, optional)
!         <outname>_grid.f32   (optional, gridfile given): stress (6, mean of
!                              the tets around the nearest node) and velocity
!                              (3) at the nodes nearest to the points in
!                              gridfile, every gsamp steps -- Green's functions
!                              for source grid searches by reciprocity
!
! Build: gfortran -O3 -fopenmp agrid3d.f90 -o agrid3d.x
!*******************************************************************************

      MODULE a3d_global
      IMPLICIT NONE
      INTEGER, PARAMETER :: dp = KIND(1.d0)

!.... mesh
      INTEGER :: nop, not
      REAL, ALLOCATABLE :: x(:), y(:), z(:)
      INTEGER, ALLOCATABLE :: tet(:,:), region(:), nbm(:)
      INTEGER, ALLOCATABLE :: nptr(:), nadj(:)     ! node -> (tet,local) CSR
      REAL, ALLOCATABLE :: g(:,:,:)                 ! grad N: (3,4,not)
      REAL, ALLOCATABLE :: vol(:), minv(:)
      REAL :: xmin, xmax, ymin, ymax, zmin, zmax

!.... medium (per tetrahedron)
      REAL, ALLOCATABLE :: lam(:), mu(:), rhoe(:)
      REAL :: vpmax

!.... fields
      REAL, ALLOCATABLE :: vx(:), vy(:), vz(:)
      REAL, ALLOCATABLE :: sxx(:), syy(:), szz(:), syz(:), sxz(:), sxy(:)
      REAL, ALLOCATABLE :: winp(:), wins(:)

!.... source / receivers
      INTEGER :: isrc_node, isrc_tet, nrec
      INTEGER, ALLOCATABLE :: irec(:)
      REAL, ALLOCATABLE :: stf(:), seis(:,:,:)
      INTEGER, ALLOCATABLE :: isurf(:)
      INTEGER :: ngrid
      INTEGER, ALLOCATABLE :: igrid(:)

!.... parameters (namelist)
      CHARACTER(LEN=200) :: nodefile='mesh.node', elefile='mesh.ele'
      CHARACTER(LEN=200) :: outname='out', recfile='receivers.txt'
      CHARACTER(LEN=200) :: matfile=' ', stffile=' ', gridfile=' '
      INTEGER :: gsamp=0
      INTEGER :: nt=1000, isamp=1, ssamp=0, icheck=100
      REAL    :: dt=0., fac=0.9, scale=1., tmax=0.
      INTEGER :: model_type=1
      REAL    :: vp0=3000., vs0=1732., rho0=2000.
      INTEGER :: src_type=1, wavelet=1
      REAL    :: xso=0., yso=0., zso=0., f0=5., t0=0.
      REAL    :: fx=0., fy=0., fz=-1.
      REAL    :: mxx=1., myy=1., mzz=1., myz=0., mxz=0., mxy=0.
      REAL    :: abs_width=0., abs_refl=1.e-3
      LOGICAL :: abs_top=.FALSE.

      NAMELIST /par3d/ nodefile, elefile, outname, recfile, matfile, &
           stffile, nt, tmax, isamp, ssamp, icheck, dt, fac, scale, model_type, &
           vp0, vs0, rho0, src_type, wavelet, xso, yso, zso, f0, t0, &
           fx, fy, fz, mxx, myy, mzz, myz, mxz, mxy, abs_width, abs_refl, &
           abs_top, gridfile, gsamp
      END MODULE a3d_global

!*******************************************************************************
      PROGRAM agrid3d
      USE a3d_global
      IMPLICIT NONE
      CHARACTER(LEN=200) :: parfile
      INTEGER :: it, u
      REAL(dp) :: t1, t2, omp_get_wtime
      EXTERNAL omp_get_wtime

      parfile = 'agrid3d.par'
      IF (COMMAND_ARGUMENT_COUNT() > 0) CALL GET_COMMAND_ARGUMENT(1, parfile)
      OPEN(NEWUNIT=u, FILE=parfile, STATUS='OLD')
      READ(u, NML=par3d)
      CLOSE(u)

      CALL read_mesh
      CALL geometry
      CALL model
      CALL lumped_mass
      ALLOCATE(winp(nop), wins(not))
      winp = 1.; wins = 1.
      IF (dt <= 0.) CALL stable_dt
      IF (tmax > 0.) nt = CEILING(tmax/dt)
      CALL absorbing
      CALL source_receivers

      ALLOCATE(vx(nop), vy(nop), vz(nop))
      ALLOCATE(sxx(not), syy(not), szz(not), syz(not), sxz(not), sxy(not))
      vx=0.; vy=0.; vz=0.
      sxx=0.; syy=0.; szz=0.; syz=0.; sxz=0.; sxy=0.

      WRITE(*,'(A,I8,A,ES11.4,A,ES11.4,A)') ' time loop: nt =', nt, &
           '  dt =', dt, ' s  (T =', nt*dt, ' s)'
      t1 = omp_get_wtime()
      DO it = 1, nt
         CALL update_velocity(it)
         CALL update_stress
         CALL record(it)
         IF (MOD(it, icheck) == 0) THEN
            t2 = omp_get_wtime()
            WRITE(*,'(A,I7,A,ES11.3,A,F8.1,A)') ' it =', it, '  max|v| =', &
                 MAXVAL(ABS(vz)), '  elapsed', t2-t1, ' s'
            IF (MAXVAL(ABS(vz)) /= MAXVAL(ABS(vz))) STOP ' NaN -- unstable'
         ENDIF
      ENDDO
      CALL write_output
      IF (ngrid > 0) CLOSE(78)
      WRITE(*,*) 'done'
      END PROGRAM agrid3d

!*******************************************************************************
! read TetGen .node / .ele
!*******************************************************************************
      SUBROUTINE read_mesh
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: u, i, j, ndim, nattr, nb, idx, base, nper, iattr
      REAL :: attrv(20), bmv
      INTEGER :: nn(4)
      CHARACTER(LEN=400) :: line

      OPEN(NEWUNIT=u, FILE=nodefile, STATUS='OLD')
      CALL next_line(u, line)
      READ(line,*) nop, ndim, nattr, nb
      IF (ndim /= 3) STOP ' node file is not 3D'
      ALLOCATE(x(nop), y(nop), z(nop), nbm(nop))
      nbm = 0
      base = 1
      DO i = 1, nop
         CALL next_line(u, line)
         IF (nb == 1) THEN
            READ(line,*) idx, x(i), y(i), z(i), (attrv(j), j=1,nattr), bmv
            nbm(i) = NINT(bmv)
         ELSE
            READ(line,*) idx, x(i), y(i), z(i)
         ENDIF
         IF (i == 1) base = idx
      ENDDO
      CLOSE(u)
      x = x*scale; y = y*scale; z = z*scale

      OPEN(NEWUNIT=u, FILE=elefile, STATUS='OLD')
      CALL next_line(u, line)
      READ(line,*) not, nper, iattr
      IF (nper /= 4) STOP ' only linear tetrahedra (4 nodes) supported'
      ALLOCATE(tet(4,not), region(not))
      region = 1
      DO i = 1, not
         CALL next_line(u, line)
         IF (iattr > 0) THEN
            READ(line,*) idx, nn, attrv(1)
            region(i) = NINT(attrv(1))
         ELSE
            READ(line,*) idx, nn
         ENDIF
         tet(:,i) = nn + (1 - base)
      ENDDO
      CLOSE(u)

      xmin=MINVAL(x); xmax=MAXVAL(x); ymin=MINVAL(y); ymax=MAXVAL(y)
      zmin=MINVAL(z); zmax=MAXVAL(z)
      WRITE(*,'(A,I10,A,I11)') ' nodes:', nop, '   tetrahedra:', not
      WRITE(*,'(A,6F11.1)') ' box:', xmin, xmax, ymin, ymax, zmin, zmax
      END SUBROUTINE read_mesh

      SUBROUTINE next_line(u, line)        ! skip comments / empty lines
      IMPLICIT NONE
      INTEGER :: u
      CHARACTER(LEN=*) :: line
      DO
         READ(u,'(A)') line
         line = ADJUSTL(line)
         IF (LEN_TRIM(line) > 0 .AND. line(1:1) /= '#') EXIT
      ENDDO
      END SUBROUTINE next_line

!*******************************************************************************
! volumes, shape-function gradients, node -> tet adjacency
!*******************************************************************************
      SUBROUTINE geometry
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: e, a, k, itmp
      INTEGER, ALLOCATABLE :: cnt(:)
      REAL(dp) :: p(3,4), d1(3), d2(3), d3(3), c23(3), c31(3), c12(3), det
      REAL :: vmin

      ALLOCATE(g(3,4,not), vol(not))
      DO e = 1, not
         DO a = 1, 4
            p(:,a) = (/ REAL(x(tet(a,e)),dp), REAL(y(tet(a,e)),dp), &
                        REAL(z(tet(a,e)),dp) /)
         ENDDO
         d1 = p(:,2)-p(:,1); d2 = p(:,3)-p(:,1); d3 = p(:,4)-p(:,1)
         det = DOT_PRODUCT(d1, cross(d2,d3))
         IF (det < 0.) THEN                 ! fix orientation
            itmp = tet(3,e); tet(3,e) = tet(4,e); tet(4,e) = itmp
            d2 = p(:,4)-p(:,1); d3 = p(:,3)-p(:,1); det = -det
         ENDIF
         c23 = cross(d2,d3); c31 = cross(d3,d1); c12 = cross(d1,d2)
         g(:,2,e) = REAL(c23/det)
         g(:,3,e) = REAL(c31/det)
         g(:,4,e) = REAL(c12/det)
         g(:,1,e) = -(g(:,2,e)+g(:,3,e)+g(:,4,e))
         vol(e) = REAL(det/6._dp)
      ENDDO
      vmin = MINVAL(vol)
      WRITE(*,'(A,ES11.3,A,ES11.3)') ' tet volume min', vmin, '  max', MAXVAL(vol)
      IF (vmin <= 0.) STOP ' degenerate tetrahedron'

!.... CSR: for every node the list of (tet, local corner)
      ALLOCATE(cnt(nop), nptr(nop+1), nadj(4*not))
      cnt = 0
      DO e = 1, not
         DO a = 1, 4
            cnt(tet(a,e)) = cnt(tet(a,e)) + 1
         ENDDO
      ENDDO
      nptr(1) = 1
      DO a = 1, nop
         nptr(a+1) = nptr(a) + cnt(a)
      ENDDO
      cnt = 0
      DO e = 1, not
         DO a = 1, 4
            k = tet(a,e)
            nadj(nptr(k)+cnt(k)) = 4*(e-1) + a
            cnt(k) = cnt(k) + 1
         ENDDO
      ENDDO
      WRITE(*,'(A,I4,A,F6.1)') ' tets per node: max', MAXVAL(nptr(2:)-nptr(:nop)), &
           '  mean', REAL(4*not)/nop
      DEALLOCATE(cnt)
      CONTAINS
      FUNCTION cross(a, b)
      REAL(dp) :: cross(3), a(3), b(3)
      cross = (/ a(2)*b(3)-a(3)*b(2), a(3)*b(1)-a(1)*b(3), a(1)*b(2)-a(2)*b(1) /)
      END FUNCTION cross
      END SUBROUTINE geometry

!*******************************************************************************
! medium: model_type 1 homogeneous, 2 per region from matfile
!         (lines: region vp vs rho)
!*******************************************************************************
      SUBROUTINE model
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: u, ios, r, nreg
      REAL :: vp, vs, rho
      REAL :: tab(3,1000)
      LOGICAL :: have(1000)

      ALLOCATE(lam(not), mu(not), rhoe(not))
      IF (model_type == 1) THEN
         rhoe = rho0; mu = rho0*vs0**2; lam = rho0*vp0**2 - 2.*mu
         vpmax = vp0
      ELSE
         have = .FALSE.; nreg = 0
         OPEN(NEWUNIT=u, FILE=matfile, STATUS='OLD')
         DO
            READ(u,*,IOSTAT=ios) r, vp, vs, rho
            IF (ios /= 0) EXIT
            tab(:,r) = (/ vp, vs, rho /); have(r) = .TRUE.; nreg = nreg+1
         ENDDO
         CLOSE(u)
         IF (.NOT. ALL(have(region))) STOP ' region without material in matfile'
         rhoe = tab(3,region); mu = rhoe*tab(2,region)**2
         lam = rhoe*tab(1,region)**2 - 2.*mu
         vpmax = MAXVAL(tab(1,region))
         WRITE(*,'(A,I4,A)') ' model:', nreg, ' regions read'
      ENDIF
      END SUBROUTINE model

      SUBROUTINE lumped_mass
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: e, a
      ALLOCATE(minv(nop))
      minv = 0.
      DO e = 1, not
         DO a = 1, 4
            minv(tet(a,e)) = minv(tet(a,e)) + 0.25*rhoe(e)*vol(e)
         ENDDO
      ENDDO
      minv = 1./minv
      END SUBROUTINE lumped_mass

!*******************************************************************************
! stable time step: power iteration on M^-1 K, dt = fac * 2/sqrt(lambda_max)
!*******************************************************************************
      SUBROUTINE stable_dt
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: iter
      REAL(dp) :: lmax, nrm
      REAL, ALLOCATABLE :: ux(:), uy(:), uz(:), fxn(:), fyn(:), fzn(:)

      ALLOCATE(ux(nop), uy(nop), uz(nop), fxn(nop), fyn(nop), fzn(nop))
      ALLOCATE(sxx(not), syy(not), szz(not), syz(not), sxz(not), sxy(not))
      CALL RANDOM_NUMBER(ux); CALL RANDOM_NUMBER(uy); CALL RANDOM_NUMBER(uz)
      ux = ux-0.5; uy = uy-0.5; uz = uz-0.5
      lmax = 0.
      DO iter = 1, 60
         nrm = SQRT(SUM(REAL(ux,dp)**2+REAL(uy,dp)**2+REAL(uz,dp)**2))
         ux = REAL(ux/nrm); uy = REAL(uy/nrm); uz = REAL(uz/nrm)
         sxx=0.; syy=0.; szz=0.; syz=0.; sxz=0.; sxy=0.
         CALL strain_rate_to_stress(ux, uy, uz, 1.)      ! sigma = C eps(u)
         CALL nodal_force(fxn, fyn, fzn)                  ! f = -K u
         fxn = -fxn*minv; fyn = -fyn*minv; fzn = -fzn*minv
         lmax = SQRT(SUM(REAL(fxn,dp)**2+REAL(fyn,dp)**2+REAL(fzn,dp)**2))
         ux = fxn; uy = fyn; uz = fzn
      ENDDO
      dt = REAL(fac*2._dp/SQRT(1.02_dp*lmax))
      WRITE(*,'(A,ES11.4,A,F5.2,A)') ' stable dt =', dt, ' s  (fac =', fac, ')'
      DEALLOCATE(ux, uy, uz, fxn, fyn, fzn, sxx, syy, szz, syz, sxz, sxy)
      END SUBROUTINE stable_dt

!*******************************************************************************
! absorbing zones (Cerjan taper), width abs_width [m] from sides and bottom
!*******************************************************************************
      SUBROUTINE absorbing
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: i, e
      REAL :: beta, nc
      IF (abs_width <= 0.) RETURN
      nc = abs_width/(vpmax*dt)                   ! steps to cross the zone
      beta = SQRT(-0.75*LOG(abs_refl)/nc)
      DO i = 1, nop
         winp(i) = taper(dist(x(i), y(i), z(i)))
      ENDDO
      DO e = 1, not
         wins(e) = taper(dist(SUM(x(tet(:,e)))/4., SUM(y(tet(:,e)))/4., &
                              SUM(z(tet(:,e)))/4.))
      ENDDO
      WRITE(*,'(A,F8.1,A,F7.4)') ' absorbing zone', abs_width, &
           ' m, edge factor per step', MINVAL(winp)
      CONTAINS
      REAL FUNCTION dist(xx, yy, zz)
      REAL :: xx, yy, zz
      dist = MIN(xx-xmin, xmax-xx, yy-ymin, ymax-yy, zz-zmin)
      IF (abs_top) dist = MIN(dist, zmax-zz)
      END FUNCTION dist
      REAL FUNCTION taper(dd)
      REAL :: dd
      IF (dd >= abs_width) THEN
         taper = 1.
      ELSE
         taper = EXP(-(beta*(abs_width-dd)/abs_width)**2)
      ENDIF
      END FUNCTION taper
      END SUBROUTINE absorbing

!*******************************************************************************
! source (nearest node / containing tet), wavelet, receivers, snapshot nodes
!*******************************************************************************
      SUBROUTINE source_receivers
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: u, ios, i, e, n
      REAL :: xr, yr, zr, t, a, d, dmin
      REAL, ALLOCATABLE :: ts(:), vs(:)

!.... source location
      isrc_node = MINLOC((x-xso)**2+(y-yso)**2+(z-zso)**2, 1)
      isrc_tet = 1; dmin = HUGE(1.)
      DO e = 1, not
         d = (SUM(x(tet(:,e)))/4.-xso)**2 + (SUM(y(tet(:,e)))/4.-yso)**2 + &
             (SUM(z(tet(:,e)))/4.-zso)**2
         IF (d < dmin) THEN; dmin = d; isrc_tet = e; ENDIF
      ENDDO
      IF (src_type == 1) THEN
         WRITE(*,'(A,3F10.2)') ' point force at node', x(isrc_node), y(isrc_node), z(isrc_node)
      ELSE
         WRITE(*,'(A,I10)') ' moment tensor in tetrahedron', isrc_tet
      ENDIF

!.... source time function at t = (it-1)*dt
      ALLOCATE(stf(nt))
      IF (t0 <= 0.) t0 = 1.2/f0
      IF (wavelet == 1) THEN                       ! Ricker
         DO i = 1, nt
            a = (3.14159265*f0*((i-1)*dt - t0))**2
            stf(i) = (1.-2.*a)*EXP(-a)
         ENDDO
      ELSE                                         ! from file: t value
         n = 0
         OPEN(NEWUNIT=u, FILE=stffile, STATUS='OLD')
         DO; READ(u,*,IOSTAT=ios) t, a; IF (ios /= 0) EXIT; n = n+1; ENDDO
         REWIND(u); ALLOCATE(ts(n), vs(n))
         DO i = 1, n; READ(u,*) ts(i), vs(i); ENDDO
         CLOSE(u)
         DO i = 1, nt
            t = (i-1)*dt
            IF (t <= ts(1) .OR. t >= ts(n)) THEN
               stf(i) = 0.
            ELSE
               e = COUNT(ts <= t)
               stf(i) = vs(e) + (vs(e+1)-vs(e))*(t-ts(e))/(ts(e+1)-ts(e))
            ENDIF
         ENDDO
      ENDIF

!.... receivers: nearest node
      nrec = 0
      OPEN(NEWUNIT=u, FILE=recfile, STATUS='OLD')
      DO; READ(u,*,IOSTAT=ios) xr, yr, zr; IF (ios /= 0) EXIT; nrec = nrec+1; ENDDO
      REWIND(u)
      ALLOCATE(irec(nrec), seis(3,nrec,(nt-1)/isamp+1))
      seis = 0.
      DO i = 1, nrec
         READ(u,*) xr, yr, zr
         irec(i) = MINLOC((x-xr)**2+(y-yr)**2+(z-zr)**2, 1)
      ENDDO
      CLOSE(u)
      WRITE(*,'(A,I5)') ' receivers:', nrec

!.... grid points for reciprocal Green's functions: nearest node
      ngrid = 0
      IF (LEN_TRIM(gridfile) > 0 .AND. gsamp > 0) THEN
         OPEN(NEWUNIT=u, FILE=gridfile, STATUS='OLD')
         DO; READ(u,*,IOSTAT=ios) xr, yr, zr; IF (ios /= 0) EXIT; ngrid = ngrid+1; ENDDO
         REWIND(u)
         ALLOCATE(igrid(ngrid))
         DO i = 1, ngrid
            READ(u,*) xr, yr, zr
            igrid(i) = MINLOC((x-xr)**2+(y-yr)**2+(z-zr)**2, 1)
         ENDDO
         CLOSE(u)
         OPEN(78, FILE=TRIM(outname)//'_grid.f32', ACCESS='STREAM', STATUS='REPLACE')
         WRITE(78) ngrid, (nt-1)/gsamp+1, REAL(gsamp*dt), x(igrid), y(igrid), z(igrid)
         WRITE(*,'(A,I8)') ' grid points (reciprocal Green''s functions):', ngrid
      ENDIF

!.... surface nodes for snapshots
      IF (ssamp > 0) THEN
         n = COUNT(nbm == 1)
         ALLOCATE(isurf(n))
         isurf = PACK((/ (i, i=1,nop) /), nbm == 1)
         OPEN(NEWUNIT=u, FILE=TRIM(outname)//'_surf_xyz.f32', ACCESS='STREAM', &
              STATUS='REPLACE')
         WRITE(u) n, x(isurf), y(isurf), z(isurf)
         CLOSE(u)
         OPEN(77, FILE=TRIM(outname)//'_surf_vz.f32', ACCESS='STREAM', STATUS='REPLACE')
      ENDIF
      END SUBROUTINE source_receivers

!*******************************************************************************
! sigma += dt_fac * C : eps(v)       (3D pder12)
!*******************************************************************************
      SUBROUTINE strain_rate_to_stress(ux, uy, uz, dtf)
      USE a3d_global
      IMPLICIT NONE
      REAL, INTENT(IN) :: ux(nop), uy(nop), uz(nop), dtf
      INTEGER :: e, a, n
      REAL :: dxx, dxy, dxz, dyx, dyy, dyz, dzx, dzy, dzz, dv, l, m

!$OMP PARALLEL DO PRIVATE(e,a,n,dxx,dxy,dxz,dyx,dyy,dyz,dzx,dzy,dzz,dv,l,m) SCHEDULE(STATIC)
      DO e = 1, not
         dxx=0.; dxy=0.; dxz=0.; dyx=0.; dyy=0.; dyz=0.; dzx=0.; dzy=0.; dzz=0.
         DO a = 1, 4
            n = tet(a,e)
            dxx = dxx + g(1,a,e)*ux(n); dxy = dxy + g(2,a,e)*ux(n); dxz = dxz + g(3,a,e)*ux(n)
            dyx = dyx + g(1,a,e)*uy(n); dyy = dyy + g(2,a,e)*uy(n); dyz = dyz + g(3,a,e)*uy(n)
            dzx = dzx + g(1,a,e)*uz(n); dzy = dzy + g(2,a,e)*uz(n); dzz = dzz + g(3,a,e)*uz(n)
         ENDDO
         l = lam(e)*dtf; m = mu(e)*dtf
         dv = dxx + dyy + dzz
         sxx(e) = (sxx(e) + l*dv + 2.*m*dxx)*wins(e)
         syy(e) = (syy(e) + l*dv + 2.*m*dyy)*wins(e)
         szz(e) = (szz(e) + l*dv + 2.*m*dzz)*wins(e)
         syz(e) = (syz(e) + m*(dyz+dzy))*wins(e)
         sxz(e) = (sxz(e) + m*(dxz+dzx))*wins(e)
         sxy(e) = (sxy(e) + m*(dxy+dyx))*wins(e)
      ENDDO
!$OMP END PARALLEL DO
      END SUBROUTINE strain_rate_to_stress

!*******************************************************************************
! nodal force f_a = - sum_e V_e sigma_e grad N_a     (3D pder21, gather)
!*******************************************************************************
      SUBROUTINE nodal_force(fxn, fyn, fzn)
      USE a3d_global
      IMPLICIT NONE
      REAL, INTENT(OUT) :: fxn(nop), fyn(nop), fzn(nop)
      INTEGER :: n, k, e, a
      REAL :: gx, gy, gz, sx, sy, sz

!$OMP PARALLEL DO PRIVATE(n,k,e,a,gx,gy,gz,sx,sy,sz) SCHEDULE(STATIC)
      DO n = 1, nop
         sx = 0.; sy = 0.; sz = 0.
         DO k = nptr(n), nptr(n+1)-1
            e = (nadj(k)-1)/4 + 1
            a = nadj(k) - 4*(e-1)
            gx = g(1,a,e)*vol(e); gy = g(2,a,e)*vol(e); gz = g(3,a,e)*vol(e)
            sx = sx - (sxx(e)*gx + sxy(e)*gy + sxz(e)*gz)
            sy = sy - (sxy(e)*gx + syy(e)*gy + syz(e)*gz)
            sz = sz - (sxz(e)*gx + syz(e)*gy + szz(e)*gz)
         ENDDO
         fxn(n) = sx; fyn(n) = sy; fzn(n) = sz
      ENDDO
!$OMP END PARALLEL DO
      END SUBROUTINE nodal_force

!*******************************************************************************
      SUBROUTINE update_velocity(it)
      USE a3d_global
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: it
      REAL, ALLOCATABLE, SAVE :: fxn(:), fyn(:), fzn(:)
      INTEGER :: a, n

      IF (.NOT. ALLOCATED(fxn)) ALLOCATE(fxn(nop), fyn(nop), fzn(nop))
      CALL nodal_force(fxn, fyn, fzn)

      IF (src_type == 1) THEN                       ! point force
         n = isrc_node
         fxn(n) = fxn(n) + fx*stf(it)
         fyn(n) = fyn(n) + fy*stf(it)
         fzn(n) = fzn(n) + fz*stf(it)
      ELSE                                          ! moment tensor: f_a = M grad N_a
         DO a = 1, 4
            n = tet(a,isrc_tet)
            fxn(n) = fxn(n) + stf(it)*(mxx*g(1,a,isrc_tet) + mxy*g(2,a,isrc_tet) + mxz*g(3,a,isrc_tet))
            fyn(n) = fyn(n) + stf(it)*(mxy*g(1,a,isrc_tet) + myy*g(2,a,isrc_tet) + myz*g(3,a,isrc_tet))
            fzn(n) = fzn(n) + stf(it)*(mxz*g(1,a,isrc_tet) + myz*g(2,a,isrc_tet) + mzz*g(3,a,isrc_tet))
         ENDDO
      ENDIF

!$OMP PARALLEL DO SCHEDULE(STATIC)
      DO n = 1, nop
         vx(n) = (vx(n) + dt*minv(n)*fxn(n))*winp(n)
         vy(n) = (vy(n) + dt*minv(n)*fyn(n))*winp(n)
         vz(n) = (vz(n) + dt*minv(n)*fzn(n))*winp(n)
      ENDDO
!$OMP END PARALLEL DO
      END SUBROUTINE update_velocity

      SUBROUTINE update_stress
      USE a3d_global
      IMPLICIT NONE
      CALL strain_rate_to_stress(vx, vy, vz, dt)
      END SUBROUTINE update_stress

!*******************************************************************************
! velocities are at t = (it-1/2)*dt
!*******************************************************************************
      SUBROUTINE record(it)
      USE a3d_global
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: it
      INTEGER :: j
      IF (MOD(it-1, isamp) == 0) THEN
         j = (it-1)/isamp + 1
         seis(1,:,j) = vx(irec); seis(2,:,j) = vy(irec); seis(3,:,j) = vz(irec)
      ENDIF
      IF (ssamp > 0) THEN
         IF (MOD(it, ssamp) == 0) WRITE(77) vz(isurf)
      ENDIF
      IF (ngrid > 0) THEN
         IF (MOD(it-1, gsamp) == 0) CALL record_grid
      ENDIF
      END SUBROUTINE record

!.... volume-weighted mean stress of the tets around each grid node + velocity
!     (stress at t = it*dt, velocity at t = (it-1/2)*dt)
      SUBROUTINE record_grid
      USE a3d_global
      IMPLICIT NONE
      REAL, ALLOCATABLE :: buf(:,:)
      INTEGER :: i, n, k, e
      REAL :: w, s(6)
      ALLOCATE(buf(9,ngrid))
!$OMP PARALLEL DO PRIVATE(i,n,k,e,w,s)
      DO i = 1, ngrid
         n = igrid(i); s = 0.; w = 0.
         DO k = nptr(n), nptr(n+1)-1
            e = (nadj(k)-1)/4 + 1
            s = s + vol(e)*(/ sxx(e), syy(e), szz(e), syz(e), sxz(e), sxy(e) /)
            w = w + vol(e)
         ENDDO
         buf(1:6,i) = s/w
         buf(7:9,i) = (/ vx(n), vy(n), vz(n) /)
      ENDDO
!$OMP END PARALLEL DO
      WRITE(78) buf
      DEALLOCATE(buf)
      END SUBROUTINE record_grid

      SUBROUTINE write_output
      USE a3d_global
      IMPLICIT NONE
      INTEGER :: u, i, j, k
      OPEN(NEWUNIT=u, FILE=TRIM(outname)//'_rec.txt', STATUS='REPLACE')
      WRITE(u,'(A)') '# receiver  node   x   y   z   (velocities at t=(it-1/2)*dt)'
      DO i = 1, nrec
         WRITE(u,'(2I10,3F12.2)') i, irec(i), x(irec(i)), y(irec(i)), z(irec(i))
      ENDDO
      CLOSE(u)
      OPEN(NEWUNIT=u, FILE=TRIM(outname)//'_seis.txt', STATUS='REPLACE')
      DO j = 1, SIZE(seis,3)
         WRITE(u,'(ES14.6,3000ES14.5)') ((j-1)*isamp+0.5)*dt, &
              ((seis(i,k,j), i=1,3), k=1,nrec)
      ENDDO
      CLOSE(u)
      IF (ssamp > 0) CLOSE(77)
      END SUBROUTINE write_output
