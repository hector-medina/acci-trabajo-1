mpiexec -n 1  ./lsqr    -file /scratch/Seminario_ACCI/A32_30.petsc \
                        -fileb /scratch/Seminario_ACCI/b32_30_forbild.petsc \
                        -filex x_lsqr_32.m \
                        -ksp_max_it 1000 \
                        -ksp_rtol 1e-8 \
                        -ksp_monitor \
                        -ksp_view \
                        -ksp_converged_reason