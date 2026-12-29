# Required packages ki list banana
packages <- c(
  "clusterProfiler",  # GO enrichment analysis ke liye
  "org.Hs.eg.db",     # Human gene annotation database
  "enrichplot"        # GO results ke graphs banane ke liye
)

# Check karna ki packages installed hain ya nahi
package_status <- sapply(
  packages,
  requireNamespace,
  quietly = TRUE
)

# Package installation status display karna
print(package_status)