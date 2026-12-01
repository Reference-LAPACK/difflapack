! CHBGVX_D: Derivative of CHBGVX (generalized Hermitian banded eigenvalue problem)
! Uses Giles formula for generalized Hermitian eigenvalue problems
! Expands banded matrices to full for derivative computation

SUBROUTINE CHBGVX_D(itype, jobz, range, uplo, n, kd, ab, abd, ldab, bb, bbd, ldbb, vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, &
                   work, workd, lwork, liwork, iwork, iworkd, ifail, info)
  IMPLICIT NONE

  INTEGER, INTENT(IN) :: itype, ldab, ldbb, ldz, lwork, liwork, n, kd, il, iu
  INTEGER, INTENT(OUT) :: m
  CHARACTER(LEN=1), INTENT(IN) :: range
  REAL, INTENT(IN) :: abstol, vl, vu
  CHARACTER(LEN=1), INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(OUT) :: info
  COMPLEX, INTENT(INOUT) :: ab(ldab, *), abd(ldab, *)
  COMPLEX, INTENT(INOUT) :: bb(ldbb, *)
  COMPLEX, INTENT(IN) :: bbd(ldbb, *)
  REAL, INTENT(OUT) :: w(*), wd(*)
  COMPLEX, INTENT(OUT) :: z(ldz, *), zd(ldz, *)
  COMPLEX :: work(*), workd(*)
  INTEGER :: iwork(*), iworkd(*), ifail(*)

  COMPLEX, ALLOCATABLE :: a_full(:,:), ad_full(:,:), b_full(:,:), bd_full(:,:)
  COMPLEX, ALLOCATABLE :: z_local(:,:), zd_local(:,:)
  COMPLEX, ALLOCATABLE :: B_orig(:,:)
  COMPLEX, ALLOCATABLE :: dA_v(:,:), dB_v(:,:), B_v(:,:)
  REAL, ALLOCATABLE :: vBv_vec(:)
  COMPLEX, ALLOCATABLE :: Fmat(:,:)
  COMPLEX, ALLOCATABLE :: q_zhbgvx(:,:)
  COMPLEX, ALLOCATABLE :: ab_local(:,:), bb_local(:,:)
  REAL, ALLOCATABLE :: rwork_local(:)

  COMPLEX, PARAMETER :: CZERO = (0.0E0, 0.0E0)
  COMPLEX, PARAMETER :: CONE = (1.0E0, 0.0E0)
  REAL, PARAMETER :: DZERO = 0.0E0
  REAL, PARAMETER :: EIG_TOL = 1.0E-4
  REAL, PARAMETER :: DEF_TOL = 1.0E-5

  INTEGER :: i, j, k
  COMPLEX :: v_dA_v, v_dB_v, numer
  REAL :: lambda_i, denom, diff_mag
  LOGICAL :: compute_z

  LOGICAL, EXTERNAL :: LSAME
  EXTERNAL :: CHBGVX, CGEMM, CLACPY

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
        a_full(j, i) = CONJG(a_full(i, j))
        ad_full(j, i) = CONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = MAX(1, j-KD), j
        b_full(i, j) = BB(KD+1+i-j, j)
        bd_full(i, j) = BBD(KD+1+i-j, j)
        b_full(j, i) = CONJG(b_full(i, j))
        bd_full(j, i) = CONJG(bd_full(i, j))
      END DO
    END DO
  ELSE
    DO j = 1, N
      DO i = j, MIN(N, j+KD)
        a_full(i, j) = AB(1+i-j, j)
        ad_full(i, j) = ABD(1+i-j, j)
        a_full(j, i) = CONJG(a_full(i, j))
        ad_full(j, i) = CONJG(ad_full(i, j))
      END DO
    END DO
    DO j = 1, N
      DO i = j, MIN(N, j+KD)
        b_full(i, j) = BB(1+i-j, j)
        bd_full(i, j) = BBD(1+i-j, j)
        b_full(j, i) = CONJG(b_full(i, j))
        bd_full(j, i) = CONJG(bd_full(i, j))
      END DO
    END DO
  END IF

  ALLOCATE(B_orig(N, N))
  CALL CLACPY('A', N, N, b_full, N, B_orig, N)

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
  CALL CHBGVX(jobz, range, uplo, N, KD, KD, ab_local, LDAB, bb_local, LDBB, q_zhbgvx, N, &
              VL, VU, IL, IU, ABSTOL, M, W, Z, LDZ, WORK, rwork_local, IWORK, IFAIL, INFO)

  DEALLOCATE(ab_local, bb_local, q_zhbgvx, rwork_local)

  IF (INFO /= 0) THEN
    DEALLOCATE(a_full, ad_full, b_full, bd_full, B_orig)
    RETURN
  END IF

  IF (compute_z) THEN
    ALLOCATE(z_local(N, M), zd_local(N, M))
    CALL CLACPY('A', N, M, Z, LDZ, z_local, N)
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
    CALL CGEMM('N', 'N', N, M, N, CONE, ad_full, N, z_local, N, CZERO, dA_v, N)
    CALL CGEMM('N', 'N', N, M, N, CONE, bd_full, N, z_local, N, CZERO, dB_v, N)
    CALL CGEMM('N', 'N', N, M, N, CONE, B_orig, N, z_local, N, CZERO, B_v, N)
  END IF

  IF (compute_z) THEN
    DO i = 1, M
      vBv_vec(i) = DZERO
      DO k = 1, N
        vBv_vec(i) = vBv_vec(i) + REAL(CONJG(z_local(k, i)) * B_v(k, i))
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
        v_dA_v = v_dA_v + CONJG(z_local(k, i)) * dA_v(k, i)
      END DO

      v_dB_v = CZERO
      DO k = 1, N
        v_dB_v = v_dB_v + CONJG(z_local(k, i)) * dB_v(k, i)
      END DO

      numer = v_dA_v - CMPLX(lambda_i, 0.0E0) * v_dB_v
      denom = vBv_vec(i)
      WD(i) = REAL(numer) / denom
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
          Fmat(i, j) = CONE / CMPLX(W(i) - W(j), 0.0E0)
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
            numer = numer + CONJG(z_local(k, j)) * (dA_v(k, i) - CMPLX(lambda_i, 0.0E0) * dB_v(k, i))
          END DO
          denom = vBv_vec(j)
          IF (ABS(denom) > DEF_TOL) THEN
            numer = numer / CMPLX(denom, 0.0E0)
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
        v_dB_v = v_dB_v + CONJG(z_local(k, i)) * dB_v(k, i)
      END DO
      numer = -v_dB_v / CMPLX(2.0E0, 0.0E0)
      DO k = 1, N
        zd_local(k, i) = zd_local(k, i) + numer * z_local(k, i)
      END DO
    END DO

    DEALLOCATE(Fmat)
  END IF

  DEALLOCATE(dA_v, dB_v, B_v, vBv_vec)
  DEALLOCATE(B_orig, a_full, ad_full, b_full, bd_full)
  IF (compute_z) THEN
    CALL CLACPY('A', N, M, zd_local, N, ZD, LDZ)
    DEALLOCATE(z_local, zd_local)
  END IF

END SUBROUTINE CHBGVX_D
