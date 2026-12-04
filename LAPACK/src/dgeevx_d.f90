!  DGEEVX_D: Forward-mode differentiated DGEEVX (expert version of DGEEV)
!
!  Uses the same perturbation theory formula as DGEEV for eigenvalue/eigenvector
!  derivatives. The additional outputs (condition numbers, balancing) are primal-only.
!
!  IMPORTANT: This routine will return INFO with special codes:
!    INFO = -200: Near-defective matrix detected (|u_i^H * v_i| < tol)
!    INFO = -201: Repeated eigenvalues detected (|λ_i - λ_j| < tol)
!
!  =====================================================================
SUBROUTINE DGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad, lda, wr, wrd, wi, wid, &
                    vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, &
                    rconde, rcondv, work, workd, lwork, iwork, info)
  IMPLICIT NONE
  ! TODO: Implement eigenvector derivatives for complex conjugate pairs
  ! and left eigenvector derivatives, see Giles (2008), Sec. 6.

  ! Arguments
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  INTEGER :: iwork(*)
  DOUBLE PRECISION, INTENT(OUT) :: abnrm
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: wr(*), wrd(*), wi(*), wid(*)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  DOUBLE PRECISION, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  DOUBLE PRECISION, INTENT(OUT) :: scale(*), rconde(*), rcondv(*)
  DOUBLE PRECISION :: work(*), workd(*)

  ! Parameters
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  ! Local Scalars
  INTEGER :: i, j, k, ii, jj, lwmin
  DOUBLE PRECISION :: uv_real, uv_imag, uv_mag
  DOUBLE PRECISION :: udav_real, udav_imag
  DOUBLE PRECISION :: diff_real, diff_imag, diff_mag
  DOUBLE PRECISION :: numer_real, coef_real, denom
  LOGICAL :: compute_vl, compute_vr

  ! Local Arrays
  DOUBLE PRECISION, ALLOCATABLE :: dA_vr(:,:), uv_r(:), uv_i(:)

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: DGEEVX, LSAME, DGEMM

  compute_vl = LSAME(jobvl, 'V')
  compute_vr = LSAME(jobvr, 'V')

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 3 * N
    IF (.NOT. (LSAME(sense, 'N') .OR. LSAME(sense, 'E'))) THEN
      lwmin = MAX(lwmin, N * N + 6 * N)
    END IF
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -27
    RETURN
  END IF

  ! Call DGEEVX to get eigenvalues and eigenvectors
  CALL DGEEVX(balanc, 'V', 'V', sense, N, A, LDA, WR, WI, VL, LDVL, VR, LDVR, &
              ILO, IHI, SCALE, ABNRM, RCONDE, RCONDV, WORK, LWORK, IWORK, INFO)

  IF (INFO /= 0) RETURN

  ALLOCATE(dA_vr(N, N), uv_r(N), uv_i(N))

  ! Initialize derivatives to zero
  DO i = 1, N
    wrd( i) = DZERO
    wid( i) = DZERO
    DO j = 1, N
      vld(j, i) = DZERO
      vrd(j, i) = DZERO
    END DO
  END DO

  ! Compute dA * VR
  CALL DGEMM('N', 'N', N, N, N, 1.0D0, AD, LDA, VR, LDVR, 0.0D0, dA_vr, N)

  ! Compute u_i^H * v_i and check for defectiveness
  i = 1
  DO WHILE (i <= N)
    IF (ABS(WI(i)) > EIG_TOL) THEN
      uv_real = DZERO
      uv_imag = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k,i)*VR(k,i) + VL(k,i+1)*VR(k,i+1)
        uv_imag = uv_imag + VL(k,i)*VR(k,i+1) - VL(k,i+1)*VR(k,i)
      END DO
      uv_r(i) = uv_real
      uv_i(i) = uv_imag
      uv_r(i+1) = uv_real
      uv_i(i+1) = -uv_imag
      
      uv_mag = SQRT(uv_real**2 + uv_imag**2)
      IF (uv_mag < DEF_TOL) THEN
        INFO = -200
        DEALLOCATE(dA_vr, uv_r, uv_i)
        RETURN
      END IF
      i = i + 2
    ELSE
      uv_real = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k,i)*VR(k,i)
      END DO
      uv_r(i) = uv_real
      uv_i(i) = DZERO
      
      IF (ABS(uv_real) < DEF_TOL) THEN
        INFO = -200
        DEALLOCATE(dA_vr, uv_r, uv_i)
        RETURN
      END IF
      i = i + 1
    END IF
  END DO

  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff_real = WR(i) - WR(j)
      diff_imag = WI(i) - WI(j)
      diff_mag = SQRT(diff_real**2 + diff_imag**2)
      IF (diff_mag < EIG_TOL) THEN
        IF (.NOT. (ABS(WI(i) + WI(j)) < EIG_TOL .AND. ABS(WR(i) - WR(j)) < EIG_TOL)) THEN
          INFO = -201
          DEALLOCATE(dA_vr, uv_r, uv_i)
          RETURN
        END IF
      END IF
    END DO
  END DO

  ! Eigenvalue derivatives
  i = 1
  DO WHILE (i <= N)
    IF (ABS(WI(i)) > EIG_TOL) THEN
      udav_real = DZERO
      udav_imag = DZERO
      DO k = 1, N
        udav_real = udav_real + VL(k,i)*dA_vr(k,i) + VL(k,i+1)*dA_vr(k,i+1)
        udav_imag = udav_imag + VL(k,i)*dA_vr(k,i+1) - VL(k,i+1)*dA_vr(k,i)
      END DO
      
      denom = uv_r(i)**2 + uv_i(i)**2
      wrd( i) = (udav_real*uv_r(i) + udav_imag*uv_i(i)) / denom
      wid( i) = (udav_imag*uv_r(i) - udav_real*uv_i(i)) / denom
      wrd( i+1) = wrd( i)
      wid( i+1) = -wid( i)
      
      i = i + 2
    ELSE
      udav_real = DZERO
      DO k = 1, N
        udav_real = udav_real + VL(k,i)*dA_vr(k,i)
      END DO
      wrd( i) = udav_real / uv_r(i)
      wid( i) = DZERO
      
      i = i + 1
    END IF
  END DO

  ! Eigenvector derivatives for real eigenvalues
  DO ii = 1, N
    IF (ABS(WI(ii)) < EIG_TOL) THEN
      DO jj = 1, N
        IF (jj /= ii .AND. ABS(WI(jj)) < EIG_TOL) THEN
          diff_real = WR(ii) - WR(jj)
          
          numer_real = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
          END DO
          
          coef_real = numer_real / (diff_real * uv_r(jj))
          
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) + coef_real * VR(k,jj)
          END DO
        END IF
      END DO
    END IF
  END DO

  IF (.NOT. compute_vl) THEN
    DO j = 1, N
      DO i = 1, N
        vld(i, j) = DZERO
      END DO
    END DO
  END IF
  
  IF (.NOT. compute_vr) THEN
    DO j = 1, N
      DO i = 1, N
        vrd(i, j) = DZERO
      END DO
    END DO
  END IF

  DEALLOCATE(dA_vr, uv_r, uv_i)

END SUBROUTINE DGEEVX_D








