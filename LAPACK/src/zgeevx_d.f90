!  ZGEEVX_D: Forward-mode differentiated ZGEEVX (expert version of ZGEEV)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  general complex nonsymmetric matrix using classical perturbation theory.
!  Expert version with balancing, condition numbers, and reciprocal
!  condition numbers.
!
!  Formula (for distinct eigenvalues):
!    dλ_i = (u_i^H * dA * v_i) / (u_i^H * v_i)
!    dv_i = Σ_{j≠i} [(u_j^H * dA * v_i) / ((λ_i - λ_j) * (u_j^H * v_j))] * v_j
!    du_i = Σ_{j≠i} [(v_j^H * dA^H * u_i) / ((λ_i* - λ_j*) * (v_j^H * u_j))] * u_j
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
SUBROUTINE ZGEEVX_D(balanc, jobvl, jobvr, sense, n, a, ad, lda, w, wd, &
                    vl, vld, ldvl, vr, vrd, ldvr, ilo, ihi, scale, abnrm, &
                    rconde, rcondv, work, workd, lwork, rwork, iwork, info)
  IMPLICIT NONE

  ! Arguments
  CHARACTER, INTENT(IN) :: balanc, jobvl, jobvr, sense
  INTEGER, INTENT(IN) :: lda, ldvl, ldvr, lwork, n
  INTEGER, INTENT(OUT) :: ilo, ihi, info
  INTEGER :: iwork(*)
  DOUBLE PRECISION, INTENT(OUT) :: abnrm
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: vl(ldvl, *), vld(ldvl, *)
  COMPLEX*16, INTENT(OUT) :: vr(ldvr, *), vrd(ldvr, *)
  DOUBLE PRECISION, INTENT(OUT) :: scale(*), rconde(*), rcondv(*)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*)

  ! Parameters
  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  ! Local Scalars
  INTEGER :: i, j, k, ii, jj, lwmin
  COMPLEX*16 :: uv, udav, diff, numer, coef, proj
  LOGICAL :: compute_vl, compute_vr

  ! Local Arrays
  COMPLEX*16, ALLOCATABLE :: dA_vr(:,:)   ! dA * VR
  COMPLEX*16, ALLOCATABLE :: dAH_vl(:,:)  ! dA^H * VL
  COMPLEX*16, ALLOCATABLE :: uv_vec(:)    ! u_i^H * v_i for each eigenvalue

  ! External
  LOGICAL :: LSAME
  EXTERNAL :: ZGEEVX, LSAME, ZGEMM

  compute_vl = LSAME(jobvl, 'V')
  compute_vr = LSAME(jobvr, 'V')

  IF (N <= 0) THEN
    LWMIN = 1
  ELSE
    LWMIN = 2 * N
    IF (.NOT. (LSAME(sense, 'N') .OR. LSAME(sense, 'E'))) THEN
      LWMIN = MAX(LWMIN, N * N + 2 * N)
    END IF
  END IF
  IF (LWORK /= -1 .AND. LWORK < LWMIN) THEN
    INFO = -25
    RETURN
  END IF

  CALL ZGEEVX(balanc, 'V', 'V', sense, N, A, LDA, W, VL, LDVL, VR, LDVR, &
              ILO, IHI, SCALE, ABNRM, RCONDE, RCONDV, WORK, LWORK, RWORK, INFO)

  IF (INFO /= 0) RETURN

  ALLOCATE(dA_vr(N, N), dAH_vl(N, N))
  ALLOCATE(uv_vec(N))

  ! Initialize derivatives to zero
  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vld(j, i) = CZERO
      vrd(j, i) = CZERO
    END DO
  END DO

  ! Compute dA * VR
  CALL ZGEMM('N', 'N', N, N, N, CONE, AD, LDA, VR, LDVR, CZERO, dA_vr, N)

  ! Compute u_i^H * v_i for each eigenvalue and check for defectiveness
  DO i = 1, N
    uv = CZERO
    DO k = 1, N
      uv = uv + CONJG(VL(k,i)) * VR(k,i)
    END DO
    uv_vec(i) = uv

    IF (ABS(uv) < DEF_TOL) THEN
      INFO = -100
      DEALLOCATE(dA_vr, dAH_vl, uv_vec)
      RETURN
    END IF
  END DO

  ! Check for repeated eigenvalues
  DO i = 1, N
    DO j = i+1, N
      diff = W(i) - W(j)
      IF (ABS(diff) < EIG_TOL) THEN
        INFO = -101
        DEALLOCATE(dA_vr, dAH_vl, uv_vec)
        RETURN
      END IF
    END DO
  END DO

  ! === Eigenvalue derivatives ===
  DO i = 1, N
    udav = CZERO
    DO k = 1, N
      udav = udav + CONJG(VL(k,i)) * dA_vr(k,i)
    END DO
    WD(i) = udav / uv_vec(i)
  END DO

  ! === Right eigenvector derivatives ===
  DO ii = 1, N
    DO jj = 1, N
      IF (jj == ii) CYCLE
      numer = CZERO
      DO k = 1, N
        numer = numer + CONJG(VL(k,jj)) * dA_vr(k,ii)
      END DO
      coef = numer / ((W(ii) - W(jj)) * uv_vec(jj))
      DO k = 1, N
        vrd(k, ii) = vrd(k, ii) + coef * VR(k, jj)
      END DO
    END DO
    ! Normalization correction
    proj = CZERO
    DO k = 1, N
      proj = proj + CONJG(VR(k,ii)) * vrd(k,ii)
    END DO
    DO k = 1, N
      vrd(k, ii) = vrd(k, ii) - proj * VR(k, ii)
    END DO
  END DO

  ! === Left eigenvector derivatives ===
  ! Compute dA^H * VL
  CALL ZGEMM('C', 'N', N, N, N, CONE, AD, LDA, VL, LDVL, CZERO, dAH_vl, N)

  DO ii = 1, N
    DO jj = 1, N
      IF (jj == ii) CYCLE
      numer = CZERO
      DO k = 1, N
        numer = numer + CONJG(VR(k,jj)) * dAH_vl(k,ii)
      END DO
      coef = numer / ((CONJG(W(ii)) - CONJG(W(jj))) * CONJG(uv_vec(jj)))
      DO k = 1, N
        vld(k, ii) = vld(k, ii) + coef * VL(k, jj)
      END DO
    END DO
    ! Normalization correction
    proj = CZERO
    DO k = 1, N
      proj = proj + CONJG(VL(k,ii)) * vld(k,ii)
    END DO
    DO k = 1, N
      vld(k, ii) = vld(k, ii) - proj * VL(k, ii)
    END DO
  END DO

  ! Zero out eigenvector derivatives user didn't request
  IF (.NOT. compute_vl) THEN
    DO j = 1, N
      DO i = 1, N
        vld(i, j) = CZERO
      END DO
    END DO
  END IF

  IF (.NOT. compute_vr) THEN
    DO j = 1, N
      DO i = 1, N
        vrd(i, j) = CZERO
      END DO
    END DO
  END IF

  DEALLOCATE(dA_vr, dAH_vl, uv_vec)

END SUBROUTINE ZGEEVX_D
