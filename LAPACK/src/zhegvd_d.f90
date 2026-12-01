!  ZHEGVD_D: Forward-mode differentiated ZHEGVD (generalized Hermitian eigenvalue)
!
!  Derivative formula (for distinct eigenvalues):
!    dλ_i = Re(v_i^H * (dA - λ_i*dB) * v_i) / Re(v_i^H * B * v_i)
!
!  =====================================================================
SUBROUTINE ZHEGVD_D(itype, jobz, uplo, n, a, ad, lda, b, bd, ldb, w, wd, &
                   work, workd, lwork, rwork, rworkd, lrwork, iwork, liwork, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, lda, ldb, lwork, lrwork, liwork, n
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(INOUT) :: ad(lda, *)
  COMPLEX*16, INTENT(INOUT) :: b(ldb, *)
  COMPLEX*16, INTENT(IN) :: bd(ldb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  INTEGER :: iwork(*)

  COMPLEX*16, ALLOCATABLE :: z(:,:), zd(:,:)

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0
  DOUBLE PRECISION, PARAMETER :: DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0D-10

  INTEGER :: i, j, k, lwmin, lrwmin, liwmin
  DOUBLE PRECISION :: lambda_i, v_dA_v, v_dB_v, numer_real, denom
  DOUBLE PRECISION :: diff_mag
  COMPLEX*16 :: numer_cmplx
  LOGICAL :: compute_z, lquery

  COMPLEX*16, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:), Fmat(:,:)
  COMPLEX*16, ALLOCATABLE :: B_orig(:,:)

  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: ZHEGVD, ZGEMM, ZLACPY

  compute_z = LSAME(jobz, 'V')

  IF (N <= 1) THEN
    LWMIN = 1
    LRWMIN = 1
    LIWMIN = 1
  ELSE IF (compute_z) THEN
    LWMIN = 2 * N + N**2
    LRWMIN = 1 + 5 * N + 2 * N**2
    LIWMIN = 3 + 5 * N
  ELSE
    LWMIN = N + 1
    LRWMIN = N
    LIWMIN = 1
  END IF
  lquery = (LWORK == -1 .OR. LIWORK == -1 .OR. LRWORK == -1)
  IF (.NOT. lquery) THEN
    IF (LWORK < LWMIN) THEN
      INFO = -15
      RETURN
    END IF
    IF (LRWORK < LRWMIN) THEN
      INFO = -18
      RETURN
    END IF
    IF (LIWORK < LIWMIN) THEN
      INFO = -20
      RETURN
    END IF
  END IF

  IF (compute_z) THEN
    ALLOCATE(z(N, N), zd(N, N))
  END IF

  ALLOCATE(B_orig(N, N))
  CALL ZLACPY('A', N, N, B, LDB, B_orig, N)

  CALL ZHEGVD(itype, jobz, uplo, N, A, LDA, B, LDB, W, WORK, LWORK, RWORK, LRWORK, IWORK, LIWORK, INFO)

  IF (INFO /= 0) THEN
    DEALLOCATE(B_orig)
    IF (compute_z) DEALLOCATE(z, zd)
    RETURN
  END IF

  IF (compute_z) THEN
    CALL ZLACPY('A', N, N, A, LDA, Z, N)
    zd = CZERO
  END IF

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(B_orig)
        IF (compute_z) DEALLOCATE(z, zd)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(N, N), dB_v(N, N), B_v(N, N))
  ALLOCATE(vBv_vec(N))
  IF (compute_z) THEN
    ALLOCATE(Fmat(N, N))
  END IF

  DO i = 1, N
    WD(i) = DZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO

  IF (compute_z) THEN
    CALL ZGEMM('N', 'N', N, N, N, CONE, AD, LDA, Z, N, CZERO, dA_v, N)
    CALL ZGEMM('N', 'N', N, N, N, CONE, BD, LDB, Z, N, CZERO, dB_v, N)
    CALL ZGEMM('N', 'N', N, N, N, CONE, B_orig, N, Z, N, CZERO, B_v, N)
  END IF

  IF (compute_z) THEN
    DO i = 1, N
      vBv_vec(i) = DZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + DBLE(DCONJG(Z(k, i)) * B_v(k, i))
      END DO
      IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
        INFO = -300
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, z, zd)
        DEALLOCATE(Fmat)
        RETURN
      END IF
    END DO

    DO i = 1, N
      lambda_i = W(i)
      v_dA_v = DZERO
      DO k = 1, N
        v_dA_v = v_dA_v + DBLE(DCONJG(Z(k, i)) * dA_v(k, i))
      END DO
      v_dB_v = DZERO
      DO k = 1, N
        v_dB_v = v_dB_v + DBLE(DCONJG(Z(k, i)) * dB_v(k, i))
      END DO
      numer_real = v_dA_v - lambda_i * v_dB_v
      denom = vBv_vec(i)
      WD(i) = numer_real / denom
    END DO
  ELSE
    DO i = 1, N
      WD(i) = DZERO
    END DO
  END IF

  IF (compute_z) THEN
    Fmat = DZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = DONE / (W(i) - W(j))
        END IF
      END DO
    END DO

    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          numer_cmplx = CZERO
          DO k = 1, N
            numer_cmplx = numer_cmplx + DCONJG(Z(k, j)) * (dA_v(k, i) - lambda_i * dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer_cmplx = numer_cmplx / denom
            DO k = 1, N
              ZD(k, i) = ZD(k, i) + Fmat(i, j) * numer_cmplx * Z(k, j)
            END DO
          END IF
        END IF
      END DO
      v_dB_v = DZERO
      DO k = 1, N
        v_dB_v = v_dB_v + DBLE(DCONJG(Z(k, i)) * dB_v(k, i))
      END DO
      DO k = 1, N
        ZD(k, i) = ZD(k, i) - 0.5D0 * DCMPLX(v_dB_v / vBv_vec(i), DZERO) * Z(k, i)
      END DO
    END DO

    DEALLOCATE(Fmat)
  END IF

  DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig)
  IF (compute_z) THEN
    CALL ZLACPY('A', N, N, ZD, N, AD, LDA)
    DEALLOCATE(z, zd)
  END IF

END SUBROUTINE ZHEGVD_D
