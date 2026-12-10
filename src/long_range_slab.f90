!===============================================================================================!
! Long-range (dipole-dipole) interaction for slabs and other surface geometries.
!
! Two ways of adding the long-range (LR) part of the force constants to a slab built from
! bulk short-range IFCs (the _phononTB_hr.dat must hold only short-range IFCs, as written by
! q2r when Born charges and the dielectric tensor are present):
!
!  LOTO_slab_scheme = 'realspace' : D_LR(q) on a LOTO_INTERPOLATE grid is Fourier transformed to
!                                   the R vectors of HmnR and added to HmnR (truncated at the IFC
!                                   range). Also used for ribbons and surface Green's functions.
!  LOTO_slab_scheme = 'ewald2d'   : (slabs only) layer-resolved 2D Ewald sum in mixed (k_par, z)
!                                   space. Every layer couples to every other layer, no
!                                   truncation, and the k_par -> 0 limit is the 2D one.
!
! Both use the same Gaussian-damped kernel as the bulk (long_range_phonon_interaction, rgd_blk
! of QE): alpha = 1 in units of (2 pi / alat)^2, gmax = 14.
!
! Dec/2026 F. Ballester (experimental/slab-loto)
!===============================================================================================!

subroutine set_LR_in_real_space(add)
   !> Make the state of HmnR match "add": with add = T the real-space LR part is present in
   !> HmnR, with add = F it is not. D_LR(R) is computed once (build_LR_real_space) and kept.
   use para
   implicit none
   logical, intent(in) :: add

   if (.not. allocated(HmnR_LR_FT)) call build_LR_real_space()

   if (add .and. .not. added_LR_in_Real_Space) then
      HmnR = HmnR + HmnR_LR_FT
      added_LR_in_Real_Space = .true.
   elseif ((.not. add) .and. added_LR_in_Real_Space) then
      HmnR = HmnR - HmnR_LR_FT
      added_LR_in_Real_Space = .false.
   endif
end subroutine set_LR_in_real_space


subroutine build_LR_real_space()
   !> D_LR(R) = (1/N_q) sum_q D_LR(q) exp(-i q.R), mass weighted, on all R of HmnR.
   !>
   !> Replaces FT_long_range_to_R, which recomputed the Ewald sum D_LR(q) for every R and used
   !> the grid n = -N..N, i.e. fractions n/N in [-1, 1]: two periods of the BZ with the
   !> boundary counted three times. Here the grid is the periodic N1 x N2 x N3 grid
   !> q = n_i/N_i b_i, n_i = 0..N_i-1 (same spacing as before, q = 0 included), D_LR(q) is
   !> computed once per q and the q-points are distributed over the MPI processes.
   use para
   implicit none

   integer :: n1, n2, n3, iq, nq, iR, ii, jj, ia, ja, ierr
   integer :: ngr1, ngr2, ngr3
   real(dp) :: q(3), qfrac(3), arg, alat
   real(dp) :: rec(3,3)
   real(dp), allocatable :: tau(:,:)
   complex(dp), allocatable :: Dq(:,:), DR(:,:,:), DR_mpi(:,:,:)
   real(dp) :: time_start, time_end

   call now(time_start)

   ngr1 = max(1, LOTO_grid1); ngr2 = max(1, LOTO_grid2); ngr3 = max(1, LOTO_grid3)
   nq  = ngr1*ngr2*ngr3
   alat = Origin_cell%cell_parameters(1)
   rec  = Origin_cell%reciprocal_lattice*alat/twopi

   allocate(tau(3, Origin_cell%Num_atoms))
   tau = Origin_cell%Atom_position_cart/alat

   allocate(Dq(Num_wann, Num_wann), DR(Num_wann, Num_wann, Nrpts), DR_mpi(Num_wann, Num_wann, Nrpts))
   DR = 0d0; DR_mpi = 0d0

   do iq = 1+cpuid, nq, num_cpu
      n1 = (iq-1)/(ngr2*ngr3)
      n2 = mod((iq-1)/ngr3, ngr2)
      n3 = mod(iq-1, ngr3)
      qfrac = (/ dble(n1)/ngr1, dble(n2)/ngr2, dble(n3)/ngr3 /)
      q = rec(:,1)*qfrac(1) + rec(:,2)*qfrac(2) + rec(:,3)*qfrac(3)
      Dq = 0d0
      call long_range_phonon_interaction(0, 0, 0, q, .false., 1.0d0, Dq, tau, Born_Charge, rec, &
                                         Origin_cell%Num_atoms, Origin_cell%spinorbital_to_atom_index(::3))
      do iR = 1, Nrpts
         arg = twopi*(qfrac(1)*irvec(1,iR) + qfrac(2)*irvec(2,iR) + qfrac(3)*irvec(3,iR))
         DR(:,:,iR) = DR(:,:,iR) + Dq*cmplx(cos(arg), -sin(arg), dp)
      enddo
   enddo

#if defined (MPI)
   call mpi_allreduce(DR, DR_mpi, size(DR), mpi_dc, mpi_sum, mpi_cmw, ierr)
#else
   DR_mpi = DR
#endif

   if (.not. allocated(HmnR_LR_FT)) allocate(HmnR_LR_FT(Num_wann, Num_wann, Nrpts))
   do jj = 1, Num_wann
      ja = Origin_cell%spinorbital_to_atom_index(jj)
      do ii = 1, Num_wann
         ia = Origin_cell%spinorbital_to_atom_index(ii)
         HmnR_LR_FT(ii, jj, :) = DR_mpi(ii, jj, :)/dble(nq)/sqrt(Atom_Mass(ia)*Atom_Mass(ja))
      enddo
   enddo

   deallocate(tau, Dq, DR, DR_mpi)
   call now(time_end)
   if (cpuid == 0) write(stdout, '(a, 3i4, a, i8, a)') ' >> LO-TO realspace: D_LR(q) on a ', ngr1, ngr2, ngr3, &
      ' grid (', nq, ' q-points) transformed to R'
   call print_time_cost(time_start, time_end, 'build_LR_real_space')
end subroutine build_LR_real_space


subroutine lr2d_kernel(sig, a, z, F, dF, d2F)
   !> F(sig, z) = int du/(2 pi) 4 pi exp(-(u^2+sig^2)/(4 a^2)) / (u^2 + sig^2) exp(i u z)
   !>           = (pi/sig) [ e^{sig z} erfc(sig/2a + a z) + e^{-sig z} erfc(sig/2a - a z) ]
   !> and its first and second derivatives with respect to z:
   !>   dF  = pi [ e^{sig z} erfc(x+) - e^{-sig z} erfc(x-) ]
   !>   d2F = sig^2 F - 4 a sqrt(pi) exp(-sig^2/4a^2 - a^2 z^2)
   !> The products e^{+-sig z} erfc(x+-) are evaluated with erfc_scaled to avoid overflow.
   !> For sig -> 0 only dF and d2F are finite (F ~ 2 pi/sig is never needed there, see lr2d_blocks).
   use para, only : dp, pi
   implicit none
   real(dp), intent(in)  :: sig, a, z
   real(dp), intent(out) :: F, dF, d2F
   real(dp) :: g, xp, xm, Ep, Em

   if (sig < 1d-10) then
      F   = 0d0
      dF  = -2d0*pi*erf(a*z)
      d2F = -4d0*a*sqrt(pi)*exp(-a*a*z*z)
      return
   endif

   g  = exp(-sig*sig/(4d0*a*a) - a*a*z*z)
   xp = sig/(2d0*a) + a*z
   xm = sig/(2d0*a) - a*z
   if (xp >= 0d0) then
      Ep = erfc_scaled(xp)*g
   else
      Ep = exp(sig*z)*erfc(xp)
   endif
   if (xm >= 0d0) then
      Em = erfc_scaled(xm)*g
   else
      Em = exp(-sig*z)*erfc(xm)
   endif

   F   = pi/sig*(Ep + Em)
   dF  = pi*(Ep - Em)
   d2F = sig*sig*F - 4d0*a*sqrt(pi)*g
end subroutine lr2d_kernel


subroutine lr2d_blocks(kfrac, nmax, D)
   !> Layer-resolved long-range force constants of the slab at k_par (no ASR, no masses),
   !> in the units of HmnR before mass weighting: Ry/bohr^2 * (PwscftoTHz*eV2Hartree)^2.
   !>
   !> D(:,:,n) couples atom a in layer 0 (row) to atom b in layer n (column), as Hij(n) in
   !> ham_qlayer2qlayer2:  D(n) = sum_{R_par} Phi_LR(0 a ; R_par + n R3, b) exp(i k_par.R_par),
   !> with Phi_LR the Gaussian-damped dipole-dipole IFC of the bulk (same alpha as the bulk).
   !>
   !> Poisson summation over R_par and the 1D integral over k_z give
   !>   D_{a al, b be}(n) = (e^2/A) sum_{G_par} exp(-i K.tau) exp(i (b/c) zeta)
   !>                       [ A_al A'_be Mz0 + (A_al B'_be + B_al A'_be) Mz1 + B_al B'_be Mz2 ]
   !> with K = k_par + G_par, tau = tau_b + n R3 - tau_a, zeta = nhat.tau,
   !>   p = K.eps.K, b = nhat.eps.K, c = nhat.eps.nhat, s^2 = p - b^2/c, sig = s/sqrt(c),
   !>   K0 = K - (b/c) nhat, A = Z_a^T K0, B = Z_a^T nhat (A', B' for atom b),
   !>   Mz0 = F/c, Mz1 = i F'/c, Mz2 = -F''/c, F = lr2d_kernel(sig, sqrt(alpha/c), zeta).
   !> (k_z is shifted by b/c to complete the square in K.eps.K, so a general eps is allowed.)
   !> At K = 0, A = A' = 0 and only the Mz2 term survives: the depolarising field.
   use para
   implicit none
   real(dp), intent(in) :: kfrac(2)
   integer, intent(in)  :: nmax
   complex(dp), intent(out) :: D(Num_wann, Num_wann, -nmax:nmax)

   real(dp), parameter :: gmax = 14d0, e2 = 2d0
   real(dp) :: R1(3), R2(3), R3(3), nhat(3), area, b1(3), b2(3), kpar(3), Kvec(3), K0(3)
   real(dp) :: alat, alph, Kmax, epsn(3), p, bb, c, s2, sig, sa, tau(3), zeta
   real(dp) :: F, dF, d2F
   complex(dp) :: ph, Mz0, Mz1, Mz2
   integer :: m1, m2, ngm1, ngm2, n, ia, ib, al, be, nat, i0, j0
   logical :: zeroK
   real(dp), allocatable :: pos(:,:), Aa(:,:), Ba(:,:)
   real(dp), external :: norm

   nat = Origin_cell%Num_atoms
   allocate(pos(3, nat), Aa(3, nat), Ba(3, nat))
   pos = Origin_cell%Atom_position_cart

   R1 = Rua_newcell; R2 = Rub_newcell; R3 = Ruc_newcell
   call cross_product(R1, R2, nhat)
   area = norm(nhat)
   nhat = nhat/area
   !> in-plane reciprocal vectors of the 2D lattice (R1, R2)
   call cross_product(R2, nhat, b1); b1 = twopi*b1/area
   call cross_product(nhat, R1, b2); b2 = twopi*b2/area
   kpar = kfrac(1)*b1 + kfrac(2)*b2

   alat = Origin_cell%cell_parameters(1)
   alph = (twopi/alat)**2
   !> s^2 >= lambda_min(eps) K^2 >= K^2 (eps_inf >= 1), so |K| <= Kmax covers s^2/4 alpha < gmax
   Kmax = sqrt(4d0*alph*gmax)
   ngm1  = int((Kmax + norm(kpar))*norm(R1)/twopi) + 1
   ngm2  = int((Kmax + norm(kpar))*norm(R2)/twopi) + 1

   epsn = matmul(Diele_Tensor, nhat)
   c    = dot_product(nhat, epsn)
   sa   = sqrt(alph/c)

   do ia = 1, nat
      do al = 1, 3
         Ba(al, ia) = dot_product(nhat, Born_Charge(ia, :, al))
      enddo
   enddo

   D = 0d0
   do m1 = -ngm1, ngm1
      do m2 = -ngm2, ngm2
         Kvec = kpar + m1*b1 + m2*b2
         p  = dot_product(Kvec, matmul(Diele_Tensor, Kvec))
         bb = dot_product(epsn, Kvec)
         s2 = p - bb*bb/c
         if (s2/(4d0*alph) >= gmax) cycle
         sig = sqrt(max(s2, 0d0)/c)
         zeroK = (sig < 1d-10)
         K0 = Kvec - (bb/c)*nhat
         do ia = 1, nat
            do al = 1, 3
               Aa(al, ia) = dot_product(K0, Born_Charge(ia, :, al))
            enddo
         enddo

         do n = -nmax, nmax
            do ib = 1, nat
               j0 = 3*(ib-1)
               do ia = 1, nat
                  i0 = 3*(ia-1)
                  tau  = pos(:, ib) + n*R3 - pos(:, ia)
                  zeta = dot_product(nhat, tau)
                  ph   = exp(cmplx(0d0, -dot_product(Kvec, tau) + bb/c*zeta, dp))
                  call lr2d_kernel(sig, sa, zeta, F, dF, d2F)
                  Mz2 = cmplx(-d2F/c, 0d0, dp)
                  if (zeroK) then
                     do be = 1, 3
                        do al = 1, 3
                           D(i0+al, j0+be, n) = D(i0+al, j0+be, n) + ph*Ba(al, ia)*Ba(be, ib)*Mz2
                        enddo
                     enddo
                  else
                     Mz0 = cmplx(F/c, 0d0, dp)
                     Mz1 = cmplx(0d0, dF/c, dp)
                     do be = 1, 3
                        do al = 1, 3
                           D(i0+al, j0+be, n) = D(i0+al, j0+be, n) + ph*( &
                                Aa(al, ia)*Aa(be, ib)*Mz0 &
                              + (Aa(al, ia)*Ba(be, ib) + Ba(al, ia)*Aa(be, ib))*Mz1 &
                              + Ba(al, ia)*Ba(be, ib)*Mz2 )
                        enddo
                     enddo
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo

   D = D*(e2/area)*(PwscftoTHz*eV2Hartree)**2
   deallocate(pos, Aa, Ba)
end subroutine lr2d_blocks


subroutine slab_long_range_2d(kfrac, HLR)
   !> Long-range part of the slab dynamical matrix at k_par (LOTO_slab_scheme = 'ewald2d'):
   !> lr2d_blocks for all layer differences, the acoustic sum rule of the LR part inside the
   !> slab (on-site: minus sum over all slab atoms of D(k_par = 0), as rgd_blk does in bulk, so
   !> the surface layers lose their missing LR bonds), and mass weighting.
   use para
   implicit none
   real(dp), intent(in) :: kfrac(2)
   complex(dp), intent(out) :: HLR(Num_wann*Nslab, Num_wann*Nslab)

   complex(dp), allocatable :: D(:,:,:)
   complex(dp), allocatable, save :: Sasr(:,:,:)   ! (Num_wann, 3, Nslab): on-site ASR blocks per layer
   integer :: i1, i2, l, n, ia, ja, ii, jj, nat, r0
   real(dp), allocatable, save :: msq(:)

   nat = Origin_cell%Num_atoms
   allocate(D(Num_wann, Num_wann, -(Nslab-1):(Nslab-1)))

   if (.not. allocated(Sasr)) then
      allocate(Sasr(Num_wann, 3, Nslab), msq(Num_wann))
      do ii = 1, Num_wann
         msq(ii) = sqrt(Atom_Mass(Origin_cell%spinorbital_to_atom_index(ii)))
      enddo
      call lr2d_blocks((/0d0, 0d0/), Nslab-1, D)
      Sasr = 0d0
      do l = 1, Nslab
         do n = 1-l, Nslab-l
            do ja = 1, nat
               Sasr(:, :, l) = Sasr(:, :, l) + D(:, 3*(ja-1)+1:3*ja, n)
            enddo
         enddo
      enddo
   endif

   call lr2d_blocks(kfrac, Nslab-1, D)

   !> same block layout as ham_slab_raw: block (row i2, column i1) = D(i1 - i2)
   do i1 = 1, Nslab
      do i2 = 1, Nslab
         HLR((i2-1)*Num_wann+1:i2*Num_wann, (i1-1)*Num_wann+1:i1*Num_wann) = D(:, :, i1-i2)
      enddo
   enddo

   do l = 1, Nslab
      r0 = (l-1)*Num_wann
      do ia = 1, nat
         HLR(r0+3*(ia-1)+1:r0+3*ia, r0+3*(ia-1)+1:r0+3*ia) = &
         HLR(r0+3*(ia-1)+1:r0+3*ia, r0+3*(ia-1)+1:r0+3*ia) - Sasr(3*(ia-1)+1:3*ia, :, l)
      enddo
   enddo

   do l = 1, Nslab
      do ii = 1, Num_wann
         HLR((l-1)*Num_wann+ii, :) = HLR((l-1)*Num_wann+ii, :)/msq(ii)
         HLR(:, (l-1)*Num_wann+ii) = HLR(:, (l-1)*Num_wann+ii)/msq(ii)
      enddo
   enddo

   deallocate(D)
end subroutine slab_long_range_2d


subroutine test_slab_LR2D()
   !> Bulk-limit check of lr2d_blocks (run when the environment variable SIMPHONY_TEST_LR2D is set).
   !> sum_n D(n) exp(i 2 pi theta n) must equal the bulk D_LR(q) at q = k1 b1' + k2 b2' + theta b3'
   !> up to the q-independent ASR on-site term of long_range_phonon_interaction, so differences
   !> between two theta are compared.
   use para
   implicit none
   integer, parameter :: nmax = 200
   real(dp) :: kf(2), th(2), q(3), rec(3,3), alat, err, ref
   real(dp), allocatable :: tau(:,:)
   complex(dp), allocatable :: D(:,:,:), Ds(:,:,:), Db(:,:,:)
   integer :: it, n, ik
   real(dp) :: ktest(2,3)
   real(dp) :: time_start, time_end

   if (cpuid /= 0) return
   ktest(:,1) = (/0.13d0, 0.07d0/)
   ktest(:,2) = (/0.02d0, 0.00d0/)
   ktest(:,3) = (/0.31d0, 0.27d0/)
   th = (/0.0d0, 0.37d0/)
   alat = Origin_cell%cell_parameters(1)
   rec  = Origin_cell%reciprocal_lattice*alat/twopi
   allocate(tau(3, Origin_cell%Num_atoms))
   tau = Origin_cell%Atom_position_cart/alat
   allocate(D(Num_wann, Num_wann, -nmax:nmax), Ds(Num_wann, Num_wann, 2), Db(Num_wann, Num_wann, 2))

   write(stdout, '(a)') ' >> test_slab_LR2D: bulk limit of the layer-resolved 2D Ewald sum'
   do ik = 1, 3
      kf = ktest(:, ik)
      call now(time_start)
      call lr2d_blocks(kf, nmax, D)
      call now(time_end)
      do it = 1, 2
         Ds(:,:,it) = 0d0
         do n = -nmax, nmax
            Ds(:,:,it) = Ds(:,:,it) + D(:,:,n)*exp(cmplx(0d0, twopi*th(it)*n, dp))
         enddo
         q = kf(1)*Cell_defined_by_surface%reciprocal_lattice(:,1) + kf(2)*Cell_defined_by_surface%reciprocal_lattice(:,2) &
           + th(it)*Cell_defined_by_surface%reciprocal_lattice(:,3)
         q = q*alat/twopi
         Db(:,:,it) = 0d0
         call long_range_phonon_interaction(0, 0, 0, q, .false., 1.0d0, Db(:,:,it), tau, Born_Charge, rec, &
                                            Origin_cell%Num_atoms, Origin_cell%spinorbital_to_atom_index(::3))
      enddo
      err = maxval(abs((Ds(:,:,1)-Ds(:,:,2)) - (Db(:,:,1)-Db(:,:,2))))
      ref = maxval(abs(Db(:,:,1)-Db(:,:,2)))
      write(stdout, '(a, 2f8.4, a, es11.3, a, es11.3, a, es11.3, a, f8.3, a)') '    k_par =', kf, &
         '  max|dD_slab - dD_bulk| =', err, '  max|dD_bulk| =', ref, '  hermiticity =', &
         maxval(abs(D(:,:,1) - conjg(transpose(D(:,:,-1))))), '  (', time_end-time_start, ' s)'
   enddo
   deallocate(tau, D, Ds, Db)
end subroutine test_slab_LR2D
