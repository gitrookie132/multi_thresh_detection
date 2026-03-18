# 安装并加载必要的包
# install.packages("odbc")
# install.packages("DBI")
library(DBI)
library(odbc)

# 登录信息
server <- "210.34.5.211"
database <- "MFL1_TRDMIN_YYYYMM"
username <- "gta"
password <- "jjxy.2018"

# 创建数据库连接
con <- dbConnect(odbc(),
                 Driver   = "ODBC Driver 17 for SQL Server",
                 Server   = server,
                 Database = database,
                 UID      = username,
                 PWD      = password,
                 Port     = 1433)  # 如果是默认端口可不写

# 查询
query <- "SELECT DISTINCT symbol 
          FROM SEL1_TRDMIN_200301.dbo.SZL1_TRDMIN15_200301 
          ORDER BY symbol"

# 执行查询并读取数据到 R
code_list <- dbGetQuery(con, query)

# 查看结果
head(code_list)

# 关闭连接
dbDisconnect(con)
