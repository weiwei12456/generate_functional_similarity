# 解析命令行参数
args <- commandArgs(trailingOnly = TRUE)
input_kegg <- args[1]    # KEGG通路数据输入文件
selected_methods <- strsplit(args[2], ",")[[1]]  # 选择的计算方法
output_dir <- args[3]    # 输出目录

# 加载必要的包
suppressPackageStartupMessages({
    library(tidyverse)
    library(pheatmap)
    library(parallel)  # 添加parallel包用于多核计算
})

# 读取KEGG通路数据
kegg_pathways <- read.table(input_kegg, header=TRUE, row.names=1)

# 计算功能相似性（支持多种相似性指数）- 多核版本
calc_similarity <- function(mat, method) {
    n <- nrow(mat)
    sim_mat <- matrix(0, n, n)
    rownames(sim_mat) <- colnames(sim_mat) <- rownames(mat)
    
    # 获取可用的CPU核心数
    num_cores <- min(detectCores() - 1, n)  # 确保核心数不超过矩阵大小
    
    # 创建计算函数
    calc_similarity_single <- function(i, j) {
        x <- mat[i,]
        y <- mat[j,]
        switch(method,
            "jaccard" = {
                intersection <- sum(x & y)
                union <- sum(x | y)
                intersection/union
            },
            "sorensen" = {
                intersection <- sum(x & y)
                2 * intersection/(sum(x) + sum(y))
            },
            "ochiai" = {
                intersection <- sum(x & y)
                intersection/sqrt(sum(x) * sum(y))
            },
            "simple_matching" = {
                match <- sum(x == y)
                match/length(x)
            },
            "pearson" = {
                cor(x, y)
            },
            "bray_curtis" = {
                sum(abs(x - y))/sum(x + y)
            },
            "euclidean" = {
                sqrt(sum((x - y)^2))
            },
            "manhattan" = {
                sum(abs(x - y))
            },
            "canberra" = {
                sum(abs(x - y)/(abs(x) + abs(y)), na.rm = TRUE)
            },
            "kulczynski" = {
                intersection <- sum(pmin(x, y))
                sum1 <- sum(x)
                sum2 <- sum(y)
                0.5 * (intersection/sum1 + intersection/sum2)
            },
            "morisita_horn" = {
                sum1 <- sum(x)
                sum2 <- sum(y)
                2 * sum(x * y)/(sum1 + sum2)
            },
            stop(paste("不支持的相似性计算方法:", method))
        )
    }
    
    # 创建任务矩阵
    indices <- expand.grid(i = 1:n, j = 1:n)
    
    # 使用parLapply进行并行计算
    cl <- makeCluster(num_cores)
    on.exit(stopCluster(cl))
    
    # 导出必要的对象到集群
    clusterExport(cl, c("mat", "method"), envir = environment())
    
    # 并行计算
    results <- parLapply(cl, 1:nrow(indices), function(k) {
        i <- indices$i[k]
        j <- indices$j[k]
        val <- calc_similarity_single(i, j)
        c(i, j, val)
    })
    
    # 填充结果矩阵
    for(res in results) {
        sim_mat[res[1], res[2]] <- res[3]
    }
    
    return(sim_mat)
}

# 主程序
main <- function() {
    # 创建输出目录（如果不存在）
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    
    # 为每个选择的方法计算并保存相似性矩阵
    for(method in selected_methods) {
        # 计算相似性矩阵
        sim_matrix <- calc_similarity(kegg_pathways, method)
        # 将行名转为数据框的第一列并命名
        sim_df <- as.data.frame(sim_matrix)
        sim_df <- cbind(ID = rownames(sim_df), sim_df)  # 添加列名 "ID"
        rownames(sim_df) <- NULL  # 移除原始行名
        # 保存相似性矩阵
        write.table(sim_df,
                   file.path(output_dir, paste0(method, "_similarity.txt")),
                   quote = FALSE,
                   sep = "\t",row.names=FALSE)
        
        # 生成热图
        pdf(file.path(output_dir, paste0(method, "_heatmap.pdf")))
        pheatmap(sim_matrix,
                main = paste("Method:", method),
                color = colorRampPalette(c("white", "red"))(50))
        dev.off()
    }
    
    # 生成比较可视化
    pdf(file.path(output_dir, "similarity_comparison.pdf"), width = 15, height = 12)
    
    # 创建多页面的比较图
    for(method in selected_methods) {
        # 读取相似性矩阵
        sim_matrix <- read.table(file.path(output_dir, 
                                         paste0(method, "_similarity.txt")),
                               header = TRUE,
                               row.names = 1,
                               check.names = FALSE)
        

        # 绘制热图（添加silent=TRUE参数）
        pheatmap(as.matrix(sim_matrix),
                main = paste("Method:", method),
                color = colorRampPalette(c("white", "red"))(50),
                display_numbers = FALSE,
                fontsize = 8,
                silent = FALSE)  # 防止创建新的图形设备
        
    }
    
    # 关闭PDF设备
    dev.off()
}

# 运行主程序
tryCatch({
    main()
}, error = function(e) {
    # 错误处理
    cat(sprintf("Error: %s\n", e$message), file = stderr())
    quit(status = 1)
})
