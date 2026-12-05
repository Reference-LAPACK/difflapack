!  ZGEES_D: Forward-mode differentiated ZGEES (Complex Schur decomposition)
!
!  Eigenvalue derivatives for A = VS*T*VS^H:
!    dλ_i = y_i^H * dA * x_i / (y_i^H * x_i)
!  where x_i, y_i are right/left eigenvectors of A.
!
!  =====================================================================
SUBROUTINE ZGEES_D(jobvs, sort, select, n, a, ad, lda, sdim, w, wd, &
                   vs, vsd, ldvs, work, workd, lwork, rwork, rworkd, bwork, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobvs, sort
  INTEGER, INTENT(IN) :: lda, ldvs, lwork, n
  INTEGER, INTENT(OUT) :: sdim, info
  COMPLEX*16, INTENT(INOUT) :: a(lda, *)
  COMPLEX*16, INTENT(IN) :: ad(lda, *)
  COMPLEX*16, INTENT(OUT) :: w(*), wd(*)
  COMPLEX*16, INTENT(OUT) :: vs(ldvs, *), vsd(ldvs, *)
  COMPLEX*16 :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*), rworkd(*)
  LOGICAL :: bwork(*)
  LOGICAL, EXTERNAL :: select

  COMPLEX*16, PARAMETER :: CZERO = (0.0D0, 0.0D0)
  COMPLEX*16, PARAMETER :: CONE = (1.0D0, 0.0D0)
  DOUBLE PRECISION, PARAMETER :: EIG_TOL = 1.0D-8

  INTEGER :: i, j, kk, lwmin, m_out, info2
  DOUBLE PRECISION :: diff_mag
  COMPLEX*16, ALLOCATABLE :: T_schur(:,:), VR(:,:), VL(:,:)
  COMPLEX*16, ALLOCATABLE :: XR(:,:), YL(:,:)
  COMPLEX*16, ALLOCATABLE :: dA_x(:), ytmp(:)
  COMPLEX*16, ALLOCATABLE :: Gmat(:,:), Pmat(:,:), temp(:,:)
  COMPLEX*16 :: yhdax, yhx, cval
  DOUBLE PRECISION :: rwork_trevc(2*N)
  COMPLEX*16 :: work_trevc(2*N)

  LOGICAL :: LSAME, compute_vs, sel_all(N)
  EXTERNAL :: ZGEES, LSAME, ZGEMM, ZTREVC

  compute_vs = LSAME(jobvs, 'V')

  IF (N <= 0) THEN
    lwmin = 1
  ELSE
    lwmin = 2 * N
  END IF
  IF (LWORK /= -1 .AND. LWORK < lwmin) THEN
    INFO = -16
    RETURN
  END IF

  CALL ZGEES(jobvs, sort, select, N, A, LDA, SDIM, W, VS, LDVS, &
             WORK, LWORK, RWORK, BWORK, INFO)

  IF (INFO /= 0) RETURN

  DO i = 1, N
    WD(i) = CZERO
    DO j = 1, N
      vsd(j, i) = CZERO
    END DO
  END DO

  DO i = 1, N
    DO j = i+1, N
      diff_mag = ABS(W(i) - W(j))
      IF (diff_mag < EIG_TOL) THEN
        INFO = -200
        RETURN
      END IF
    END DO
  END DO

  ALLOCATE(T_schur(N, N), VR(N, N), VL(N, N))
  ALLOCATE(XR(N, N), YL(N, N), dA_x(N), ytmp(N))

  DO j = 1, N
    DO i = 1, N
      T_schur(i, j) = A(i, j)
    END DO
  END DO

  sel_all = .TRUE.
  CALL ZTREVC('B', 'A', sel_all, N, T_schur, N, VL, N, VR, N, N, m_out, &
              work_trevc, rwork_trevc, info2)

  CALL ZGEMM('N', 'N', N, N, N, CONE, VS, LDVS, VR, N, CZERO, XR, N)
  CALL ZGEMM('N', 'N', N, N, N, CONE, VS, LDVS, VL, N, CZERO, YL, N)

  DO i = 1, N
    CALL ZGEMV_MANUAL(N, AD, LDA, XR(1,i), dA_x)
    yhdax = CZERO
    yhx = CZERO
    DO j = 1, N
      yhdax = yhdax + DCONJG(YL(j, i)) * dA_x(j)
      yhx = yhx + DCONJG(YL(j, i)) * XR(j, i)
    END DO
    WD(i) = yhdax / yhx
  END DO

  DEALLOCATE(T_schur, VR, VL, XR, YL, dA_x, ytmp)

  ! --- Schur vector derivatives ---
  ! G = VS^H * dA * VS = P*T - T*P + dT_schur, where P = VS^H * dVS is
  ! skew-Hermitian. For i > j, dT_schur=0. Conjugating the resulting
  ! equation gives P(j,i) directly (not CONJG(P)):
  !   P(j,i) = [conj(G(i,j)) + sum_{k<j} P(k,i)*conj(T(k,j))
  !             - sum_{k>i} conj(T(i,k))*P(j,k)] / conj(T(i,i) - T(j,j))

  IF (compute_vs .AND. N > 1) THEN
    ALLOCATE(Gmat(N, N), Pmat(N, N), temp(N, N))

    CALL ZGEMM('N', 'N', N, N, N, CONE, AD, LDA, VS, LDVS, CZERO, temp, N)
    CALL ZGEMM('C', 'N', N, N, N, CONE, VS, LDVS, temp, N, CZERO, Gmat, N)

    Pmat = CZERO

    DO i = N, 2, -1
      DO j = 1, i - 1
        cval = DCONJG(Gmat(i, j))

        DO kk = 1, j - 1
          cval = cval + Pmat(kk, i) * DCONJG(A(kk, j))
        END DO

        DO kk = i + 1, N
          cval = cval - DCONJG(A(i, kk)) * Pmat(j, kk)
        END DO

        Pmat(j, i) = cval / DCONJG(A(i, i) - A(j, j))
      END DO
    END DO

    DO j = 1, N
      DO i = j + 1, N
        Pmat(i, j) = -DCONJG(Pmat(j, i))
      END DO
    END DO

    CALL ZGEMM('N', 'N', N, N, N, CONE, VS, LDVS, Pmat, N, CZERO, temp, N)
    DO j = 1, N
      DO i = 1, N
        vsd(i, j) = temp(i, j)
      END DO
    END DO
    DEALLOCATE(Gmat, Pmat, temp)
  END IF

CONTAINS

  SUBROUTINE ZGEMV_MANUAL(nn, AA, ldaa, xx, yy)
    INTEGER, INTENT(IN) :: nn, ldaa
    COMPLEX*16, INTENT(IN) :: AA(ldaa, *), xx(*)
    COMPLEX*16, INTENT(OUT) :: yy(*)
    INTEGER :: ii, jj
    DO ii = 1, nn
      yy(ii) = CZERO
      DO jj = 1, nn
        yy(ii) = yy(ii) + AA(ii, jj) * xx(jj)
      END DO
    END DO
  END SUBROUTINE

END SUBROUTINE ZGEES_D
