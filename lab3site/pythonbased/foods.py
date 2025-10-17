FOOD_INFO = {
    "beef": {"label": "Beef", "species": "Bos taurus", "group": "Meat & poultry"},
    "lamb": {"label": "Lamb", "species": "Ovis aries", "group": "Meat & poultry"},
    "goat": {"label": "Goat", "species": "Capra hircus", "group": "Meat & poultry"},
    "pork": {"label": "Pork", "species": "Sus scrofa", "group": "Meat & poultry"},
    "chicken": {"label": "Chicken", "species": "Gallus gallus", "group": "Meat & poultry"},
    "turkey": {"label": "Turkey", "species": "Meleagris gallopavo", "group": "Meat & poultry"},
    "duck": {"label": "Duck", "species": "Anas platyrhynchos", "group": "Meat & poultry"},
    "salmon": {"label": "Atlantic salmon", "species": "Salmo salar", "group": "Fish & seafood"},
    "trout": {"label": "Rainbow trout", "species": "Oncorhynchus mykiss", "group": "Fish & seafood"},
    "tilapia": {"label": "Nile tilapia", "species": "Oreochromis niloticus", "group": "Fish & seafood"},
    "cod": {"label": "Atlantic cod", "species": "Gadus morhua", "group": "Fish & seafood"},
    "shrimp": {"label": "Tiger shrimp", "species": "Penaeus monodon", "group": "Fish & seafood"},
    "rice": {"label": "Rice", "species": "Oryza sativa", "group": "Grains & legumes"},
    "corn": {"label": "Corn", "species": "Zea mays", "group": "Grains & legumes"},
    "wheat": {"label": "Wheat", "species": "Triticum aestivum", "group": "Grains & legumes"},
    "soy": {"label": "Soybean", "species": "Glycine max", "group": "Grains & legumes"},
    "barley": {"label": "Barley", "species": "Hordeum vulgare", "group": "Grains & legumes"},
    "potato": {"label": "Potato", "species": "Solanum tuberosum", "group": "Vegetables"},
    "tomato": {"label": "Tomato", "species": "Solanum lycopersicum", "group": "Vegetables"},
    "carrot": {"label": "Carrot", "species": "Daucus carota", "group": "Vegetables"},
    "cabbage": {"label": "Cabbage", "species": "Brassica oleracea", "group": "Vegetables"},
    "apple": {"label": "Apple", "species": "Malus domestica", "group": "Fruit & berries"},
    "grape": {"label": "Grape", "species": "Vitis vinifera", "group": "Fruit & berries"},
    "banana": {"label": "Banana", "species": "Musa acuminata", "group": "Fruit & berries"},
    "orange": {"label": "Orange", "species": "Citrus sinensis", "group": "Fruit & berries"},
    "strawberry": {"label": "Strawberry", "species": "Fragaria vesca", "group": "Fruit & berries"},
}


def food_info(file_name):
    key = file_name.split(".")[0]
    info = FOOD_INFO.get(key, {"label": key.title(), "species": "", "group": "Other"})
    return {"key": key, "file": file_name, **info}
