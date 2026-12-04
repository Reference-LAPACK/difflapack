!  DGEEV_D: Forward-mode differentiated DGEEV (general nonsymmetric)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  general real nonsymmetric matrix using classical perturbation theory.
!
!  Formula (for distinct eigenvalues):
!    dλ_i = (u_i^H * dA * v_i) / (u_i^H * v_i)
!    dv_i = Σ_{j≠i} [(u_j^H * dA * v_i) / ((λ_i - λ_j) * (u_j^H * v_j))] * v_j
!
!  Where u_i are left eigenvectors and v_i are right eigenvectors.
!
!  IMPORTANT: This routine will return INFO with special codes:
!    INFO = -100: Near-defective matrix detected (|u_i^H * v_i| < tol)
!    INFO = -101: Repeated eigenvalues detected (|λ_i - λ_j| < tol)
!
!  Reference: Stewart & Sun, "Matrix Perturbation Theory" (1990)
!
!  =====================================================================
SUBROUTINE DGEEV_D(jobvl, jobvr, n, a, ad, lda, wr, wrd, wi, wid, &
                   vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
  IMPLICIT NONE
  ! TODO: Implement eigenvector derivatives for complex conjugate pairs
  ! and left eigenvector derivatives, see Giles (2008), Sec. 6.

  ! Arguments
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: info
  DOUBLE PRECISION, INTENT(INOUT) :: a(lda, *)
  DOUBLE PRECISION, INTENT(IN) :: ad(lda, *)
  DOUBLE PRECISION, INTENT(OUT) :: wr(*), wrd(*), wi(*), wid(*)
  DOUBLE PRECISION, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  DOUBLE PRECISION, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  DOUBLE PRECISION :: work(*), workd(*)

  ! Parameters
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8   ! Tolerance for repeated eigenvalues
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10  ! Tolerance for defective detection

  ! Local Scalars
  INTEGER :: i, j, k, ii, jj, lwmin
  DOUBLE PRECISION :: uv_real, uv_imag, uv_mag
  DOUBLE PRECISION :: udav_real, udav_imag
  DOUBLE PRECISION :: diff_real, diff_imag, diff_mag
  DOUBLE PRECISION :: numer_real, numer_imag
  DOUBLE PRECISION :: coef_real, coef_imag, denom
  LOGICAL :: compute_vl, compute_vr

  ! Local Arrays
  DOUBLE PRECISION, ALLOCATABLE :: dA_vr(:,:)  ! dA * VR
  DOUBLE PRECISION, ALLOCATABLE :: uv_r(:), uv_i(:)  ! u^H * v for each eigenvalue

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: DGEEV, LSAME, DGEMM

  compute_vl = LSAME(jobvl, 'V')
  compute_vr = LSAME(jobvr, 'V')

  IF (N <= 0) THEN
    LWMIN = 1
  ELSE
    LWMIN = 4 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -19
    RETURN
  END IF

  ! Call DGEEV to get eigenvalues and BOTH eigenvectors (always need both for derivatives)
  CALL DGEEV('V', 'V', N, A, LDA, WR, WI, VL, LDVL, VR, LDVR, WORK, LWORK, INFO)

  IF (INFO /= 0) RETURN

  ! Allocate working arrays
  ALLOCATE(dA_vr(N, N))
  ALLOCATE(uv_r(N), uv_i(N))

  ! Initialize derivatives to zero
  DO i = 1, N
    wrd( i) = DZERO
    wid( i) = DZERO
    DO j = 1, N
      vld(j, i) = DZERO
      vrd(j, i) = DZERO
    END DO
  END DO

  ! Compute dA * VR using DGEMM
  CALL DGEMM('N', 'N', N, N, N, 1.0D0, AD, LDA, VR, LDVR, 0.0D0, dA_vr, N)

  ! Compute u_i^H * v_i for each eigenvalue and check for defectiveness
  i = 1
  DO WHILE (i <= N)
    IF (ABS(WI(i)) > EIG_TOL) THEN
      ! Complex conjugate pair at positions i and i+1
      ! u_i = VL(:,i) + i*VL(:,i+1)
      ! v_i = VR(:,i) + i*VR(:,i+1)
      ! u_i^H * v_i = (VL(:,i) - i*VL(:,i+1))^T * (VR(:,i) + i*VR(:,i+1))
      uv_real = DZERO
      uv_imag = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k,i)*VR(k,i) + VL(k,i+1)*VR(k,i+1)
        uv_imag = uv_imag + VL(k,i)*VR(k,i+1) - VL(k,i+1)*VR(k,i)
      END DO
      uv_r(i) = uv_real
      uv_i(i) = uv_imag
      uv_r(i+1) = uv_real
      uv_i(i+1) = -uv_imag  ! Conjugate
      
      uv_mag = SQRT(uv_real**2 + uv_imag**2)
      IF (uv_mag < DEF_TOL) THEN
        INFO = -100
        DEALLOCATE(dA_vr, uv_r, uv_i)
        RETURN
      END IF
      i = i + 2
    ELSE
      ! Real eigenvalue
      uv_real = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k,i)*VR(k,i)
      END DO
      uv_r(i) = uv_real
      uv_i(i) = DZERO
      
      IF (ABS(uv_real) < DEF_TOL) THEN
        INFO = -100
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
        ! Skip pairs that are conjugates of each other
        IF (.NOT. (ABS(WI(i) + WI(j)) < EIG_TOL .AND. ABS(WR(i) - WR(j)) < EIG_TOL)) THEN
          INFO = -101
          DEALLOCATE(dA_vr, uv_r, uv_i)
          RETURN
        END IF
      END IF
    END DO
  END DO

  ! Compute eigenvalue derivatives: dλ_i = (u_i^H * dA * v_i) / (u_i^H * v_i)
  i = 1
  DO WHILE (i <= N)
    IF (ABS(WI(i)) > EIG_TOL) THEN
      ! Complex eigenvalue pair
      ! u_i^H * (dA * v_i) where dA*v_i has real part dA_vr(:,i) and imag part dA_vr(:,i+1)
      udav_real = DZERO
      udav_imag = DZERO
      DO k = 1, N
        ! Real part: VL(:,i)^T * dA_vr(:,i) + VL(:,i+1)^T * dA_vr(:,i+1)
        udav_real = udav_real + VL(k,i)*dA_vr(k,i) + VL(k,i+1)*dA_vr(k,i+1)
        ! Imag part: VL(:,i)^T * dA_vr(:,i+1) - VL(:,i+1)^T * dA_vr(:,i)
        udav_imag = udav_imag + VL(k,i)*dA_vr(k,i+1) - VL(k,i+1)*dA_vr(k,i)
      END DO
      
      ! Complex division: (udav_real + i*udav_imag) / (uv_r(i) + i*uv_i(i))
      denom = uv_r(i)**2 + uv_i(i)**2
      wrd( i) = (udav_real*uv_r(i) + udav_imag*uv_i(i)) / denom
      wid( i) = (udav_imag*uv_r(i) - udav_real*uv_i(i)) / denom
      wrd( i+1) = wrd( i)
      wid( i+1) = -wid( i)
      
      i = i + 2
    ELSE
      ! Real eigenvalue
      udav_real = DZERO
      DO k = 1, N
        udav_real = udav_real + VL(k,i)*dA_vr(k,i)
      END DO
      wrd( i) = udav_real / uv_r(i)
      wid( i) = DZERO
      
      i = i + 1
    END IF
  END DO

  ! Eigenvector derivatives: dv_i = Σ_{j≠i} coef_ij * v_j
  ! where coef_ij = (u_j^H * dA * v_i) / ((λ_i - λ_j) * (u_j^H * v_j))
  ! Only compute for real eigenvalues to keep implementation tractable
  
  DO ii = 1, N
    IF (ABS(WI(ii)) < EIG_TOL) THEN
      ! Real eigenvalue ii - compute its eigenvector derivative
      DO jj = 1, N
        IF (jj /= ii .AND. ABS(WI(jj)) < EIG_TOL) THEN
          ! Both ii and jj are real eigenvalues
          diff_real = WR(ii) - WR(jj)
          
          ! u_jj^H * dA * v_ii
          numer_real = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
          END DO
          
          ! Coefficient
          coef_real = numer_real / (diff_real * uv_r(jj))
          
          ! Add contribution: VRD(:,ii) += coef_real * VR(:,jj)
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) + coef_real * VR(k,jj)
          END DO
        END IF
      END DO
    END IF
  END DO

  ! Similarly for left eigenvector derivatives (if needed)
  ! For now, we skip this and just zero out VLD
  
  ! Zero out eigenvector derivatives user didn't request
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

END SUBROUTINE DGEEV_D
