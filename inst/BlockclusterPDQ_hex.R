# Function to generate hex sticker
BlockclusterPDQ_hex <- function(filename = "BlockclusterPDQ_hexsticker.png") {
  # Load necessary libraries
  require(hexSticker)
  require(showtext)
  require(ggplot2)
  # Load custom fonts
  font_add_google("Roboto", "roboto")
  showtext_auto()

  # Create a 3x2 grid plot with different colors in each cell
  table_data <- data.frame(
    x = rep(1:3, each = 2),
    y = rep(1:2, times = 3),
    fill = c("#ff0000", "#00ff00", "#0000ff", "#ffff00", "#ff00ff", "#00ffff")
  )

  p <- ggplot(table_data, aes(x = factor(x), y = factor(y), fill = fill)) +
    geom_tile(color = "white", size = 1) +
    scale_fill_identity() +
    theme_void() +
    theme(aspect.ratio = 2/3)  # Maintain 3x2 aspect ratio

  # Create the sticker
  sticker(
    subplot = p,
    package = "BlockclusterPDQ",
    p_size = 15,
    p_color = "#ffffff",
    s_x = 1, s_y = 0.8, s_width = 1.2, s_height = 1.2,
    h_fill = "#004080",  # Background color
    h_color = "#ffffff", # Border color
    filename = filename
  )
}

# Example usage
BlockclusterPDQ_hex()
