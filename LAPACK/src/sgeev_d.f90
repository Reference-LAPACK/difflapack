!  SGEEV_D: Forward-mode differentiated SGEEV (general nonsymmetric)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  general real nonsymmetric matrix using classical perturbation theory.
!
!  Formula (for distinct eigenvalues):
!    dλ_i = (u_i^H * dA * v_i) / (u_i^H * v_i)
!    dv_i = Σ_{j≠i} [(u_j^H * dA * v_i) / ((λ_i - λ_j) * (u_j^H * v_j))] * v_j
!    du_i = Σ_{j≠i} [(v_j^H * dA^T * u_i) / ((λ_i* - λ_j*) * (v_j^H * u_j))] * u_j
!
!  Where u_i are left eigenvectors and v_i are right eigenvectors.
!  v_j^H denotes conjugate transpose (NOT plain transpose).
!
!  IMPORTANT: This routine will return INFO with special codes:
!    INFO = -100: Near-defective matrix detected (|u_i^H * v_i| < tol)
!    INFO = -101: Repeated eigenvalues detected (|λ_i - λ_j| < tol)
!
!  Reference: Stewart & Sun, "Matrix Perturbation Theory" (1990)
!
!  =====================================================================
SUBROUTINE SGEEV_D(jobvl, jobvr, n, a, ad, lda, wr, wrd, wi, wid, &
                   vl, vld, ldvl, vr, vrd, ldvr, work, workd, lwork, info)
  IMPLICIT NONE

  ! Arguments
  CHARACTER, INTENT(IN) :: jobvl, jobvr
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: info
  REAL, INTENT(INOUT) :: a(lda, *)
  REAL, INTENT(IN) :: ad(lda, *)
  REAL, INTENT(OUT) :: wr(*), wrd(*), wi(*), wid(*)
  REAL, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  REAL, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  REAL :: work(*), workd(*)

  ! Parameters
  REAL, PARAMETER :: DZERO = 0.0e0
  REAL, PARAMETER :: EIG_TOL = 1.0e-4
  REAL, PARAMETER :: DEF_TOL = 1.0e-6

  ! Local Scalars
  INTEGER :: i, j, k, ii, jj, lwmin
  REAL :: uv_real, uv_imag, uv_mag
  REAL :: udav_real, udav_imag
  REAL :: diff_real, diff_imag, diff_mag
  REAL :: numer_real, numer_imag
  REAL :: coef_real, coef_imag, denom
  LOGICAL :: compute_vl, compute_vr

  ! Local Arrays
  REAL, ALLOCATABLE :: dA_vr(:,:)   ! dA * VR
  REAL, ALLOCATABLE :: dAT_vl(:,:)  ! dA^T * VL
  REAL, ALLOCATABLE :: uv_r(:), uv_i(:)

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: SGEEV, LSAME, SGEMM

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

  CALL SGEEV('V', 'V', N, A, LDA, WR, WI, VL, LDVL, VR, LDVR, WORK, LWORK, INFO)

  IF (INFO /= 0) RETURN

  ALLOCATE(dA_vr(N, N), dAT_vl(N, N))
  ALLOCATE(uv_r(N), uv_i(N))

  DO i = 1, N
    wrd(i) = DZERO
    wid(i) = DZERO
    DO j = 1, N
      vld(j, i) = DZERO
      vrd(j, i) = DZERO
    END DO
  END DO

  CALL SGEMM('N', 'N', N, N, N, 1.0e0, AD, LDA, VR, LDVR, 0.0e0, dA_vr, N)

  ! Compute u_i^H * v_i for each eigenvalue and check for defectiveness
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
        INFO = -100
        DEALLOCATE(dA_vr, dAT_vl, uv_r, uv_i)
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
        INFO = -100
        DEALLOCATE(dA_vr, dAT_vl, uv_r, uv_i)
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
          INFO = -101
          DEALLOCATE(dA_vr, dAT_vl, uv_r, uv_i)
          RETURN
        END IF
      END IF
    END DO
  END DO

  ! === Eigenvalue derivatives ===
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
      wrd(i) = (udav_real*uv_r(i) + udav_imag*uv_i(i)) / denom
      wid(i) = (udav_imag*uv_r(i) - udav_real*uv_i(i)) / denom
      wrd(i+1) = wrd(i)
      wid(i+1) = -wid(i)
      i = i + 2
    ELSE
      udav_real = DZERO
      DO k = 1, N
        udav_real = udav_real + VL(k,i)*dA_vr(k,i)
      END DO
      wrd(i) = udav_real / uv_r(i)
      wid(i) = DZERO
      i = i + 1
    END IF
  END DO

  ! === Right eigenvector derivatives ===
  ii = 1
  DO WHILE (ii <= N)
    IF (ABS(WI(ii)) > EIG_TOL) THEN
      ! Complex conjugate pair at ii, ii+1
      jj = 1
      DO WHILE (jj <= N)
        IF (ABS(WI(jj)) > EIG_TOL) THEN
          ! Complex pair at jj, jj+1
          IF (jj /= ii) THEN
            numer_real = DZERO
            numer_imag = DZERO
            DO k = 1, N
              numer_real = numer_real + VL(k,jj)*dA_vr(k,ii) + VL(k,jj+1)*dA_vr(k,ii+1)
              numer_imag = numer_imag + VL(k,jj)*dA_vr(k,ii+1) - VL(k,jj+1)*dA_vr(k,ii)
            END DO
            diff_real = WR(ii) - WR(jj)
            diff_imag = WI(ii) - WI(jj)
            udav_real = diff_real*uv_r(jj) - diff_imag*uv_i(jj)
            udav_imag = diff_real*uv_i(jj) + diff_imag*uv_r(jj)
            denom = udav_real**2 + udav_imag**2
            coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
            coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
            DO k = 1, N
              vrd(k, ii)   = vrd(k, ii)   + coef_real*VR(k,jj) - coef_imag*VR(k,jj+1)
              vrd(k, ii+1) = vrd(k, ii+1) + coef_imag*VR(k,jj) + coef_real*VR(k,jj+1)
            END DO
          END IF
          IF (jj+1 /= ii) THEN
            numer_real = DZERO
            numer_imag = DZERO
            DO k = 1, N
              numer_real = numer_real + VL(k,jj)*dA_vr(k,ii) - VL(k,jj+1)*dA_vr(k,ii+1)
              numer_imag = numer_imag + VL(k,jj)*dA_vr(k,ii+1) + VL(k,jj+1)*dA_vr(k,ii)
            END DO
            diff_real = WR(ii) - WR(jj)
            diff_imag = WI(ii) + WI(jj)
            udav_real = diff_real*uv_r(jj+1) - diff_imag*uv_i(jj+1)
            udav_imag = diff_real*uv_i(jj+1) + diff_imag*uv_r(jj+1)
            denom = udav_real**2 + udav_imag**2
            coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
            coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
            DO k = 1, N
              vrd(k, ii)   = vrd(k, ii)   + coef_real*VR(k,jj) + coef_imag*VR(k,jj+1)
              vrd(k, ii+1) = vrd(k, ii+1) + coef_imag*VR(k,jj) - coef_real*VR(k,jj+1)
            END DO
          END IF
          jj = jj + 2
        ELSE
          ! Real eigenvalue jj
          IF (jj /= ii) THEN
            numer_real = DZERO
            numer_imag = DZERO
            DO k = 1, N
              numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
              numer_imag = numer_imag + VL(k,jj)*dA_vr(k,ii+1)
            END DO
            diff_real = WR(ii) - WR(jj)
            diff_imag = WI(ii)
            udav_real = diff_real*uv_r(jj)
            udav_imag = diff_imag*uv_r(jj)
            denom = udav_real**2 + udav_imag**2
            coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
            coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
            DO k = 1, N
              vrd(k, ii)   = vrd(k, ii)   + coef_real*VR(k,jj)
              vrd(k, ii+1) = vrd(k, ii+1) + coef_imag*VR(k,jj)
            END DO
          END IF
          jj = jj + 1
        END IF
      END DO
      ! Normalization correction
      uv_real = DZERO
      uv_imag = DZERO
      DO k = 1, N
        uv_real = uv_real + VR(k,ii)*vrd(k,ii) + VR(k,ii+1)*vrd(k,ii+1)
        uv_imag = uv_imag + VR(k,ii)*vrd(k,ii+1) - VR(k,ii+1)*vrd(k,ii)
      END DO
      DO k = 1, N
        vrd(k, ii)   = vrd(k, ii)   - uv_real*VR(k,ii) + uv_imag*VR(k,ii+1)
        vrd(k, ii+1) = vrd(k, ii+1) - uv_real*VR(k,ii+1) - uv_imag*VR(k,ii)
      END DO
      ii = ii + 2
    ELSE
      ! Real eigenvalue ii
      jj = 1
      DO WHILE (jj <= N)
        IF (jj == ii) THEN
          jj = jj + 1
          CYCLE
        END IF
        IF (ABS(WI(jj)) > EIG_TOL) THEN
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
            numer_imag = numer_imag - VL(k,jj+1)*dA_vr(k,ii)
          END DO
          diff_real = WR(ii) - WR(jj)
          diff_imag = -WI(jj)
          udav_real = diff_real*uv_r(jj) - diff_imag*uv_i(jj)
          udav_imag = diff_real*uv_i(jj) + diff_imag*uv_r(jj)
          denom = udav_real**2 + udav_imag**2
          coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
          coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) + coef_real*VR(k,jj) - coef_imag*VR(k,jj+1)
          END DO
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
            numer_imag = numer_imag + VL(k,jj+1)*dA_vr(k,ii)
          END DO
          diff_real = WR(ii) - WR(jj)
          diff_imag = WI(jj)
          udav_real = diff_real*uv_r(jj+1) - diff_imag*uv_i(jj+1)
          udav_imag = diff_real*uv_i(jj+1) + diff_imag*uv_r(jj+1)
          denom = udav_real**2 + udav_imag**2
          coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
          coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) + coef_real*VR(k,jj) + coef_imag*VR(k,jj+1)
          END DO
          jj = jj + 2
        ELSE
          diff_real = WR(ii) - WR(jj)
          numer_real = DZERO
          DO k = 1, N
            numer_real = numer_real + VL(k,jj)*dA_vr(k,ii)
          END DO
          coef_real = numer_real / (diff_real * uv_r(jj))
          DO k = 1, N
            vrd(k, ii) = vrd(k, ii) + coef_real * VR(k,jj)
          END DO
          jj = jj + 1
        END IF
      END DO
      ! Normalization correction
      uv_real = DZERO
      DO k = 1, N
        uv_real = uv_real + VR(k, ii) * vrd(k, ii)
      END DO
      DO k = 1, N
        vrd(k, ii) = vrd(k, ii) - uv_real * VR(k, ii)
      END DO
      ii = ii + 1
    END IF
  END DO

  ! === Left eigenvector derivatives ===
  CALL SGEMM('T', 'N', N, N, N, 1.0e0, AD, LDA, VL, LDVL, 0.0e0, dAT_vl, N)

  ii = 1
  DO WHILE (ii <= N)
    IF (ABS(WI(ii)) > EIG_TOL) THEN
      jj = 1
      DO WHILE (jj <= N)
        IF (ABS(WI(jj)) > EIG_TOL) THEN
          IF (jj /= ii) THEN
            numer_real = DZERO
            numer_imag = DZERO
            DO k = 1, N
              numer_real = numer_real + VR(k,jj)*dAT_vl(k,ii) + VR(k,jj+1)*dAT_vl(k,ii+1)
              numer_imag = numer_imag + VR(k,jj)*dAT_vl(k,ii+1) - VR(k,jj+1)*dAT_vl(k,ii)
            END DO
            diff_real = WR(ii) - WR(jj)
            diff_imag = -(WI(ii) - WI(jj))
            udav_real = diff_real*uv_r(jj) + diff_imag*uv_i(jj)
            udav_imag = -diff_real*uv_i(jj) + diff_imag*uv_r(jj)
            denom = udav_real**2 + udav_imag**2
            coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
            coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
            DO k = 1, N
              vld(k, ii)   = vld(k, ii)   + coef_real*VL(k,jj) - coef_imag*VL(k,jj+1)
              vld(k, ii+1) = vld(k, ii+1) + coef_imag*VL(k,jj) + coef_real*VL(k,jj+1)
            END DO
          END IF
          IF (jj+1 /= ii) THEN
            numer_real = DZERO
            numer_imag = DZERO
            DO k = 1, N
              numer_real = numer_real + VR(k,jj)*dAT_vl(k,ii) - VR(k,jj+1)*dAT_vl(k,ii+1)
              numer_imag = numer_imag + VR(k,jj)*dAT_vl(k,ii+1) + VR(k,jj+1)*dAT_vl(k,ii)
            END DO
            diff_real = WR(ii) - WR(jj)
            diff_imag = -(WI(ii) + WI(jj))
            udav_real = diff_real*uv_r(jj+1) + diff_imag*uv_i(jj+1)
            udav_imag = -diff_real*uv_i(jj+1) + diff_imag*uv_r(jj+1)
            denom = udav_real**2 + udav_imag**2
            coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
            coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
            DO k = 1, N
              vld(k, ii)   = vld(k, ii)   + coef_real*VL(k,jj) + coef_imag*VL(k,jj+1)
              vld(k, ii+1) = vld(k, ii+1) + coef_imag*VL(k,jj) - coef_real*VL(k,jj+1)
            END DO
          END IF
          jj = jj + 2
        ELSE
          IF (jj /= ii) THEN
            numer_real = DZERO
            numer_imag = DZERO
            DO k = 1, N
              numer_real = numer_real + VR(k,jj)*dAT_vl(k,ii)
              numer_imag = numer_imag + VR(k,jj)*dAT_vl(k,ii+1)
            END DO
            diff_real = WR(ii) - WR(jj)
            diff_imag = -WI(ii)
            udav_real = diff_real*uv_r(jj)
            udav_imag = diff_imag*uv_r(jj)
            denom = udav_real**2 + udav_imag**2
            coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
            coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
            DO k = 1, N
              vld(k, ii)   = vld(k, ii)   + coef_real*VL(k,jj)
              vld(k, ii+1) = vld(k, ii+1) + coef_imag*VL(k,jj)
            END DO
          END IF
          jj = jj + 1
        END IF
      END DO
      ! Normalization correction
      uv_real = DZERO
      uv_imag = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k,ii)*vld(k,ii) + VL(k,ii+1)*vld(k,ii+1)
        uv_imag = uv_imag + VL(k,ii)*vld(k,ii+1) - VL(k,ii+1)*vld(k,ii)
      END DO
      DO k = 1, N
        vld(k, ii)   = vld(k, ii)   - uv_real*VL(k,ii) + uv_imag*VL(k,ii+1)
        vld(k, ii+1) = vld(k, ii+1) - uv_real*VL(k,ii+1) - uv_imag*VL(k,ii)
      END DO
      ii = ii + 2
    ELSE
      jj = 1
      DO WHILE (jj <= N)
        IF (jj == ii) THEN
          jj = jj + 1
          CYCLE
        END IF
        IF (ABS(WI(jj)) > EIG_TOL) THEN
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VR(k,jj)*dAT_vl(k,ii)
            numer_imag = numer_imag - VR(k,jj+1)*dAT_vl(k,ii)
          END DO
          diff_real = WR(ii) - WR(jj)
          diff_imag = WI(jj)
          udav_real = diff_real*uv_r(jj) + diff_imag*uv_i(jj)
          udav_imag = -diff_real*uv_i(jj) + diff_imag*uv_r(jj)
          denom = udav_real**2 + udav_imag**2
          coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
          coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
          DO k = 1, N
            vld(k, ii) = vld(k, ii) + coef_real*VL(k,jj) - coef_imag*VL(k,jj+1)
          END DO
          numer_real = DZERO
          numer_imag = DZERO
          DO k = 1, N
            numer_real = numer_real + VR(k,jj)*dAT_vl(k,ii)
            numer_imag = numer_imag + VR(k,jj+1)*dAT_vl(k,ii)
          END DO
          diff_real = WR(ii) - WR(jj)
          diff_imag = -WI(jj)
          udav_real = diff_real*uv_r(jj+1) + diff_imag*uv_i(jj+1)
          udav_imag = -diff_real*uv_i(jj+1) + diff_imag*uv_r(jj+1)
          denom = udav_real**2 + udav_imag**2
          coef_real = (numer_real*udav_real + numer_imag*udav_imag) / denom
          coef_imag = (numer_imag*udav_real - numer_real*udav_imag) / denom
          DO k = 1, N
            vld(k, ii) = vld(k, ii) + coef_real*VL(k,jj) + coef_imag*VL(k,jj+1)
          END DO
          jj = jj + 2
        ELSE
          diff_real = WR(ii) - WR(jj)
          numer_real = DZERO
          DO k = 1, N
            numer_real = numer_real + VR(k,jj)*dAT_vl(k,ii)
          END DO
          coef_real = numer_real / (diff_real * uv_r(jj))
          DO k = 1, N
            vld(k, ii) = vld(k, ii) + coef_real * VL(k,jj)
          END DO
          jj = jj + 1
        END IF
      END DO
      ! Normalization correction
      uv_real = DZERO
      DO k = 1, N
        uv_real = uv_real + VL(k, ii) * vld(k, ii)
      END DO
      DO k = 1, N
        vld(k, ii) = vld(k, ii) - uv_real * VL(k, ii)
      END DO
      ii = ii + 1
    END IF
  END DO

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

  DEALLOCATE(dA_vr, dAT_vl, uv_r, uv_i)

END SUBROUTINE SGEEV_D
