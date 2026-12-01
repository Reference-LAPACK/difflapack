! ZHBGVX_D: Derivative of ZHBGVX (generalized Hermitian banded eigenvalue problem)
! Uses Giles formula for generalized Hermitian eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE ZHBGVX_D(itype, jobz, range, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                   work, workd, lwork, liwork, iwork, iworkd, ifail, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, ldz, lwork, liwork, n, kd, il, iu
  INTEGER, INTENT(OUT) :: m
  CHARACTER(LEN=1), INTENT(IN) :: range
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *), abd(ldab, *)
  COMPLEX*16, INTENT(INOUT) :: bb(ldbb, *)
  COMPLEX*16, INTENT(IN) :: bbd(ldbb, *)
  DOUBLE PRECISION, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX*16 :: work(*), workd(*)
  INTEGER :: iwork(*), iworkd(*), ifail(*)

  COMPLEX*16, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX*16, ALLOCATABLE :: z_local(:,:), zd_local(:,:)
  COMPLEX*16, ALLOCATABLE :: B_orig(:,:)
  COMPLEX*16, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: vBv_vec(:)
  COMPLEX*16, ALLOCATABLE :: Fmat(:,:)
  COMPLEX*16, ALLOCATABLE :: q_zhbgvx(:,:)
  COMPLEX*16, ALLOCATABLE :: ab_local(:,:), bb_local(:,:)
  DOUBLE PRECISION, ALLOCATABLE :: rwork_local(:)

  COMPLEX*16, PARAMETER :: CZERO = (0.0d0, 0.0d0)
  COMPLEX*16, PARAMETER :: CONE = (1.0d0, 0.0d0)
  DOUBLE PRECISION, PARAMETER :: DZERO = 0.0d0
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0d-8
  DOUBLE PRECISION, PARAMETER :: DEF_TOL = 1.0d-10

  INTEGER :: i, j, k
  COMPLEX*16 :: v_dA_v, v_dB_v, numer
  DOUBLE PRECISION :: lambda_i, denom, diff_mag
  LOGICAL :: compute_z

  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: ZHBGVX, ZGEMM, ZLACPY

  compute_z = LSAME(jobz, 'V')

  ALLOCATE(a_full(N, N), ad_full(N, N), b_full(N, N), bd_full(N, N))

  a_full = CZERO
  ad_full = CZERO
  b_full = CZERO
  bd_full = CZERO

  IF (LSAME(uplo, 'U')) THEN
    DO j = 1, N
      DO i = MAX(1, j-KD), j
        a_full(i, j) = AB(KD+1+i-j, j)
        ad_full(i, j) = ABD(KD+1+i-j, j)
        a_full(j, i) = DCONJG(a_full(i, j))
        ad_full(j, i) = DCONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = MAX(1, j-KD), j
        b_full(i, j) = BB(KD+1+i-j, j)
        bd_full(i, j) = BBD(KD+1+i-j, j)
        b_full(j, i) = DCONJG(b_full(i, j))
        bd_full(j, i) = DCONJG(bd_full(i, j))
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, MIN(N, j+KD)
        a_full(i, j) = AB(1+i-j, j)
        ad_full(i, j) = ABD(1+i-j, j)
        a_full(j, i) = DCONJG(a_full(i, j))
        ad_full(j, i) = DCONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = j, MIN(N, j+KD)
        b_full(i, j) = BB(1+i-j, j)
        bd_full(i, j) = BBD(1+i-j, j)
        b_full(j, i) = DCONJG(b_full(i, j))
        bd_full(j, i) = DCONJG(bd_full(i, j))
      END DO
    END DO
  END IF

  ALLOCATE(B_orig(N, N))
  CALL ZLACPY('A', N, N, b_full, N, B_orig, N)

  ALLOCATE(q_zhbgvx(N, N), ab_local(LDAB, N), bb_local(LDBB, N))
  DO j = 1, N
    DO i = 1, LDAB
      ab_local(i, j) = AB(i, j)
    END DO
    DO i = 1, LDBB
      bb_local(i, j) = BB(i, j)
    END DO
  END DO

  ALLOCATE(rwork_local(7*N))
  CALL ZHBGVX(jobz, range, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, q_zhbgvx, N, &
              VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, WORK, rwork_local, IWORK, IFAIL, INFO)

  DEALLOCATE(ab_local, bb_local, q_zhbgvx, rwork_local)

  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    RETURN
  END IF

  IF (compute_z) THEN
    ALLOCATE(z_local(N, M), zd_local(N, M))
    CALL ZLACPY('A', N, M, Z, LDZ, z_local, N)
    zd_local = CZERO
  END IF

  DO i = 1, M
    DO j = i+1, M
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -301
        DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
        IF (compute_z) DEALLOCATE(z_local, zd_local)
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(dA_v(N, M), dB_v(N, M), B_v(N, M))
  ALLOCATE(vBv_vec(M))

  DO i = 1, M
    WD(i) = DZERO
    IF (compute_z) THEN
      DO j = 1, N
        zd_local(j, i) = CZERO
      END DO
    END IF
  END DO

  IF (compute_z) THEN
    CALL ZGEMM('N', 'N', N, M, N, CONE, ad_full, N, z_local, N, CZERO, dA_v, N)
    CALL ZGEMM('N', 'N', N, M, N, CONE, bd_full, N, z_local, N, CZERO, dB_v, N)
    CALL ZGEMM('N', 'N', N, M, N, CONE, B_orig, N, z_local, N, CZERO, B_v, N)
  END IF

  IF (compute_z) THEN
    DO i = 1, M
      vBv_vec(i) = DZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + DBLE(DCONJG(z_local(k, i)) * B_v(k, i))
      END DO
      IF (ABS(vBv_vec(i)) < DEF_TOL) THEN
        INFO = -300
        DEALLOCATE(dA_v, dB_v, B_v, vBv_vec, B_orig, a_full, ad_full, b_full, bd_full)
        IF (compute_z) DEALLOCATE(z_local, zd_local)
        RETURN
      END IF
    END DO

    DO i = 1, M
      lambda_i = W(i)

      v_dA_v = CZERO
      DO k = 1, N
        v_dA_v = v_dA_v + DCONJG(z_local(k, i)) * dA_v(k, i)
      END DO

      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + DCONJG(z_local(k, i)) * dB_v(k, i)
      END DO

      numer = v_dA_v - DCMPLX(lambda_i, 0.0d0) * v_dB_v
      denom = vBv_vec(i)
      WD(i) = DBLE(numer) / denom
    END DO
  ELSE
    DO i = 1, M
      WD(i) = DZERO
    END DO
  END IF

  IF (compute_z) THEN
    ALLOCATE(Fmat(M, M))
    Fmat = CZERO
    DO i = 1, M
      DO j = 1, M
        IF (i /= j) THEN
          Fmat(i, j) = CONE / DCMPLX(W(i) - W(j), 0.0d0)
        END IF
      END DO
    END DO

    DO i = 1, M
      lambda_i = W(i)
      zd_local(:, i) = CZERO
      DO j = 1, M
        IF (i /= j) THEN
          numer = CZERO
          DO k = 1, N
            numer = numer + DCONJG(z_local(k, j)) * (dA_v(k, i) - DCMPLX(lambda_i, 0.0d0) * dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer / DCMPLX(denom, 0.0d0)
            DO k = 1, N
              zd_local(k, i) = zd_local(k, i) + Fmat(i, j) * numer * z_local(k, j)
            END DO
          END IF
        END IF
      END DO
    END DO

    DO i = 1, M
      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + DCONJG(z_local(k, i)) * dB_v(k, i)
      END DO
      numer = -v_dB_v / DCMPLX(2.0d0, 0.0d0)
      DO k = 1, N
        zd_local(k, i) = zd_local(k, i) + numer * z_local(k, i)
      END DO
    END DO

    DEALLOCATE(Fmat)
  END IF

  DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig, a_full, ad_full, b_full, bd_full)
  IF (compute_z) THEN
    CALL ZLACPY('A', N, M, zd_local, N, ZD, LDZ)
    DEALLOCATE(z_local, zd_local)
  END IF

END SUBROUTINE ZHBGVX_D
