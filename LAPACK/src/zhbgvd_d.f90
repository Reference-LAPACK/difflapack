! ZHBGVD_D: Derivative of ZHBGVD (generalized Hermitian banded eigenvalue problem)
! Uses Giles formula for generalized Hermitian eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE ZHBGVD_D(itype, jobz, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, w, wd, &
                   work, workd, lwork, iwork, iworkd, liwork, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, lwork, liwork, n, kd
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *)
  COMPLEX*16, INTENT(INOUT) :: abd(ldab, *)
  COMPLEX*16, INTENT(INOUT) :: bb(ldbb, *)
  COMPLEX*16, INTENT(IN) :: bbd(ldbb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16 :: work(*), workd(*)
  INTEGER :: iwork(*), iworkd(*)

  COMPLEX*16, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX*16, ALLOCATABLE :: z(:,:), zd(:,:)
  COMPLEX*16, ALLOCATABLE :: z_temp(:,:)
  COMPLEX*16, ALLOCATABLE :: B_orig(:,:)
  COMPLEX*16, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:)
  COMPLEX*16, ALLOCATABLE :: Fmat(:,:)

  COMPLEX*16, ALLOCATABLE :: work_zhbgvd(:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork_zhbgvd(:)
  INTEGER, ALLOCATABLE :: iwork_zhbgvd(:)
  INTEGER :: lwork_zhbgvd, lrwork_zhbgvd, liwork_zhbgvd

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0), CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0D0, DONE = 1.0D0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8, DEF_TOL = 1.0D-10

  INTEGER :: i, j, k
  DOUBLE PRECISION :: lambda_i
  COMPLEX*16 :: v_dA_v, v_dB_v, numer
  DOUBLE PRECISION :: denom, diff_mag
  LOGICAL :: compute_z

  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: ZHBGVD, ZGEMM, ZLACPY

  compute_z = LSAME(jobz, 'V')
  INFO = 0

  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))
  IF (compute_z) THEN
    ALLOCATE(z(N, N), zd(N, N))
    ALLOCATE(z_temp(N, N))
    z_temp = CZERO
  END IF

  a_full = CZERO
  ad_full = CZERO
  b_full = CZERO
  bd_full = CZERO

  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = MAX(1, j-kd), j
        a_full(i, j) = AB(KD+1+i-j, j)
        ad_full(i, j) = ABD(KD+1+i-j, j)
        a_full(j, i) = DCONJG(a_full(i, j))
        ad_full(j, i) = DCONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = MAX(1, j-kd), j
        b_full(i, j) = BB(KD+1+i-j, j)
        bd_full(i, j) = BBD(KD+1+i-j, j)
        b_full(j, i) = DCONJG(b_full(i, j))
        bd_full(j, i) = DCONJG(bd_full(i, j))
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, MIN(N, j+kd)
        a_full(i, j) = AB(1+i-j, j)
        ad_full(i, j) = ABD(1+i-j, j)
        a_full(j, i) = DCONJG(a_full(i, j))
        ad_full(j, i) = DCONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = j, MIN(N, j+kd)
        b_full(i, j) = BB(1+i-j, j)
        bd_full(i, j) = BBD(1+i-j, j)
        b_full(j, i) = DCONJG(b_full(i, j))
        bd_full(j, i) = DCONJG(bd_full(i, j))
      END DO
    END DO
  END IF

  ALLOCATE(B_orig(N, N))
  CALL ZLACPY('A', N, N, b_full, N, B_orig, N)

  IF (N <= 1) THEN
    lwork_zhbgvd = 1000
    lrwork_zhbgvd = 1000
    liwork_zhbgvd = 1000
  ELSE IF (compute_z) THEN
    lwork_zhbgvd = 10 * (2*N*N)
    lrwork_zhbgvd = 10 * (1 + 5*N + 2*N*N)
    liwork_zhbgvd = 10 * (3 + 5*N)
  ELSE
    lwork_zhbgvd = 10 * N
    lrwork_zhbgvd = 10 * N
    liwork_zhbgvd = 1000
  END IF
  lwork_zhbgvd = MAX(lwork_zhbgvd, 1000)
  lrwork_zhbgvd = MAX(lrwork_zhbgvd, 1000)
  liwork_zhbgvd = MAX(liwork_zhbgvd, 1000)

  ALLOCATE(work_zhbgvd(lwork_zhbgvd), rwork_zhbgvd(lrwork_zhbgvd), iwork_zhbgvd(liwork_zhbgvd))

  IF (compute_z) THEN
    CALL ZHBGVD(jobz, uplo, N, KD, KD, AB, LDAB, BB, LDBB, W, z_temp, N, &
         work_zhbgvd, lwork_zhbgvd, rwork_zhbgvd, lrwork_zhbgvd, iwork_zhbgvd, liwork_zhbgvd, INFO)
  ELSE
    ALLOCATE(z_temp(1, 1))
    CALL ZHBGVD(jobz, uplo, N, KD, KD, AB, LDAB, BB, LDBB, W, z_temp, 1, &
         work_zhbgvd, lwork_zhbgvd, rwork_zhbgvd, lrwork_zhbgvd, iwork_zhbgvd, liwork_zhbgvd, INFO)
    DEALLOCATE(z_temp)
  END IF

  DEALLOCATE(work_zhbgvd, rwork_zhbgvd, iwork_zhbgvd)

  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    IF (compute_z) DEALLOCATE(z, zd, z_temp)
    RETURN
  END IF

  IF (compute_z) THEN
    CALL ZLACPY('A', N, N, z_temp, N, Z, N)
    zd = CZERO
    DEALLOCATE(z_temp)
  END IF

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
        IF (compute_z) DEALLOCATE(z, zd)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(N, N), dB_v(N, N), B_v(N, N))
  ALLOCATE(vBv_vec(N))
  IF (compute_z) ALLOCATE(Fmat(N, N))

  DO i = 1, N
    WD(i) = DZERO
    IF (compute_z) THEN
      DO j = 1, N
        ZD(j, i) = CZERO
      END DO
    END IF
  END DO

  IF (compute_z) THEN
    CALL ZGEMM('N', 'N', N, N, N, CONE, ad_full, N, Z, N, CZERO, dA_v, N)
    CALL ZGEMM('N', 'N', N, N, N, CONE, bd_full, N, Z, N, CZERO, dB_v, N)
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
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full)
        IF (compute_z) DEALLOCATE(z, zd, Fmat)
        RETURN
      END IF
    END DO

    DO i = 1, N
      lambda_i = W(i)
      v_dA_v = CZERO
      DO k = 1, N
        v_dA_v = v_dA_v + DCONJG(Z(k, i)) * dA_v(k, i)
      END DO
      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + DCONJG(Z(k, i)) * dB_v(k, i)
      END DO
      numer = v_dA_v - DCMPLX(lambda_i, 0.0D0) * v_dB_v
      denom = vBv_vec(i)
      WD(i) = DBLE(numer) / denom
    END DO
  ELSE
    DO i = 1, N
      WD(i) = DZERO
    END DO
  END IF

  IF (compute_z) THEN
    Fmat = CZERO
    DO i = 1, N
      DO j = 1, N
        IF (i /= j) THEN
          Fmat(i, j) = CONE / DCMPLX(W(j) - W(i), 0.0D0)
        END IF
      END DO
    END DO

    DO i = 1, N
      lambda_i = W(i)
      DO j = 1, N
        IF (i /= j) THEN
          numer = CZERO
          DO k = 1, N
            numer = numer + DCONJG(Z(k, j)) * (dA_v(k, i) - DCMPLX(lambda_i, 0.0d0) * dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer / denom
            DO k = 1, N
              ZD(k, i) = ZD(k, i) + Fmat(i, j) * numer * Z(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO
    DEALLOCATE(Fmat)
  END IF

  DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig, a_full, ad_full, b_full, bd_full)
  IF (compute_z) DEALLOCATE(z, zd)

END SUBROUTINE ZHBGVD_D
